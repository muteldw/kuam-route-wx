"""기상청 API허브 AWS 매분자료(nph-aws2_min) → 10분 간격 자료로 줄여 저장.
1개 지점은 호출당 하루까지만 조회되므로 지점·일 단위로 반복 호출한다.
키는 환경변수 KMA_APIHUB_KEY에서만 읽고, URL·로그에 출력하지 않는다."""
import os, sys, time, urllib.error, gzip, csv, io, datetime as dt, urllib.request, urllib.parse
COLS = ['TM','STN','WD1','WS1','WDS','WSS','WD10','WS10','TA','RE','RN15','RN60','RN12H','RNDAY','HM','PA','PS','TD']
OUT = ['TM','STN','WD10','WS10','WS1_MEAN','WSS_MAX','WDS_AT_MAX','TA','RN15','HM','N1MIN']
URL = 'https://apihub.kma.go.kr/api/typ01/cgi-bin/url/nph-aws2_min'

def parse(text):
    rows = []
    for line in text.splitlines():
        s = line.strip()
        if not s or s.startswith('#'):
            continue
        parts = [p.strip() for p in s.replace(',', ' ').split()]
        if len(parts) < len(COLS) or not parts[0].isdigit():
            continue
        r = dict(zip(COLS, parts[:len(COLS)]))
        for k in COLS[2:]:
            try:
                v = float(r[k]); r[k] = None if v <= -50 else v
            except ValueError:
                r[k] = None
        rows.append(r)
    return rows

def to_10min(rows):
    """10분 구간(끝 시각 기준, 예: 09:01~09:10 → 09:10)으로 묶음."""
    bins = {}
    for r in rows:
        t = dt.datetime.strptime(r['TM'], '%Y%m%d%H%M')
        end = t + dt.timedelta(minutes=(-t.minute) % 10)
        bins.setdefault((r['STN'], end), []).append(r)
    out = []
    for (stn, end), g in sorted(bins.items()):
        last = [r for r in g if dt.datetime.strptime(r['TM'], '%Y%m%d%H%M') == end]
        ref = last[0] if last else None
        ws1 = [r['WS1'] for r in g if r['WS1'] is not None]
        gust = [(r['WSS'], r['WDS']) for r in g if r['WSS'] is not None]
        mx = max(gust) if gust else (None, None)
        out.append({'TM': end.strftime('%Y%m%d%H%M'), 'STN': stn,
            'WD10': ref and ref['WD10'], 'WS10': ref and ref['WS10'],
            'WS1_MEAN': round(sum(ws1)/len(ws1), 2) if ws1 else None,
            'WSS_MAX': mx[0], 'WDS_AT_MAX': mx[1], 'TA': ref and ref['TA'],
            'RN15': ref and ref['RN15'], 'HM': ref and ref['HM'], 'N1MIN': len(g)})
    return out

def fetch_day(stn, day, key, tries=3, hours=int(os.environ.get('CHUNK_H', '3'))):
    """하루를 hours 시간 단위로 나눠 받음(긴 조회는 시간 초과가 잦음). 401/403이면 None."""
    texts = []
    for h0 in range(0, 24, hours):
        t1 = dt.datetime.combine(day, dt.time()) + dt.timedelta(hours=h0, minutes=1)
        t2 = dt.datetime.combine(day, dt.time()) + dt.timedelta(hours=h0 + hours)
        q = urllib.parse.urlencode({'tm1': t1.strftime('%Y%m%d%H%M'), 'tm2': t2.strftime('%Y%m%d%H%M'),
            'stn': stn, 'disp': 1, 'help': 0, 'authKey': key})
        got = ''
        for i in range(tries):
            try:
                with urllib.request.urlopen(URL + '?' + q, timeout=120) as f:
                    b = f.read()
                for enc in ('utf-8', 'euc-kr'):
                    try:
                        got = b.decode(enc); break
                    except UnicodeDecodeError:
                        pass
                else:
                    got = b.decode('utf-8', 'replace')
                break
            except urllib.error.HTTPError as e:
                body = e.read()[:200].decode('utf-8', 'replace').replace(key, '***')
                print(f'  retry {stn} {t1:%m-%d %H}: HTTP {e.code} {body!r}', flush=True)
                if e.code in (401, 403): return None
                time.sleep(5 * (i + 1))
            except Exception as e:
                print(f'  retry {stn} {t1:%m-%d %H}: {type(e).__name__} {str(getattr(e, "reason", e))[:80]}', flush=True)
                time.sleep(5 * (i + 1))
        texts.append(got)
        time.sleep(0.1)
    return '\n'.join(texts)

def main(stations, year, start, end, outdir):
    import re
    k = os.environ.get('KMA_APIHUB_KEY', '')
    m = re.search(r'authKey=([A-Za-z0-9_\-]+)', k)
    key = m.group(1) if m else re.sub(r'\s', '', k)
    s = max(dt.date(year, 1, 1), start); e = min(dt.date(year, 12, 31), end)
    mon = int(os.environ.get('MONTH', '0'))
    if mon:
        ms = dt.date(year, mon, 1); me = (dt.date(year + (mon == 12), mon % 12 + 1, 1) - dt.timedelta(days=1))
        s, e = max(s, ms), min(e, me)
    os.makedirs(outdir, exist_ok=True)
    for stn in stations:
        tag = f"{year}{int(os.environ.get('MONTH','0')):02d}" if os.environ.get('MONTH') else str(year)
        path = os.path.join(outdir, f'aws10_{stn}_{tag}.csv.gz')
        recs, day, nodata, fail = [], s, 0, 0
        while day <= e:
            txt = fetch_day(stn, day, key)
            if txt is None or txt == '':
                fail += 1
                if txt is None or fail >= 3:
                    print(f'{stn}: stop after repeated errors', flush=True); break
            else:
                fail = 0
            rows = parse(txt or '')
            if not rows: nodata += 1
            recs += to_10min(rows); day += dt.timedelta(days=1)
            time.sleep(0.2)
        with gzip.open(path, 'wt', newline='') as f:
            w = csv.DictWriter(f, fieldnames=OUT); w.writeheader(); w.writerows(recs)
        print(f'{stn} {path}: {len(recs)} rows, days without data {nodata}', flush=True)

if __name__ == '__main__':
    st = [x for x in sys.argv[1].split(',') if x]
    main(st, int(sys.argv[2]), dt.date.fromisoformat(sys.argv[3]), dt.date.fromisoformat(sys.argv[4]), sys.argv[5])
