"""기상청 API허브 AWS 매분자료(nph-aws2_min)를 '정시 1회, 전 지점(stn=0)' 방식으로 받아
영역 안 모든 AWS의 정시 10분 평균풍(WD10·WS10)·1분풍·최대순간풍·기온을 월별 csv.gz로 저장.
(지점별 기간 조회는 응답이 없어 실시간 수집과 같은 호출 방식을 씀)
키는 환경변수 KMA_APIHUB_KEY에서만 읽고 출력하지 않는다.
사용: python3 fetch_snap.py YEAR MONTH START(YYYYMMDD) END(YYYYMMDD) OUTDIR"""
import os, re, sys, gzip, csv, json, time, datetime as dt, urllib.request, urllib.parse, urllib.error
from concurrent.futures import ThreadPoolExecutor
BB = dict(lon0=126.40, lon1=127.10, lat0=37.40, lat1=38.00)
k = os.environ.get('KMA_APIHUB_KEY', ''); m = re.search(r'authKey=([A-Za-z0-9_\-]+)', k)
KEY = m.group(1) if m else re.sub(r'\s', '', k)
def hub(path, **q):
    q['authKey'] = KEY
    url = 'https://apihub.kma.go.kr/api/' + path + '?' + urllib.parse.urlencode(q, safe=',')
    for i in range(3):
        try:
            with urllib.request.urlopen(url, timeout=60) as r:
                return r.read().decode('euc-kr', 'replace')
        except urllib.error.HTTPError as e:
            if e.code in (401, 403): raise SystemExit(f'HTTP {e.code}')
            err = f'HTTP {e.code}'
        except Exception as e:
            err = f'{type(e).__name__} {str(getattr(e, "reason", e))[:60]}'
        time.sleep(3 * (i + 1))
    print('  fail', q.get('tm2', path), err, flush=True); return ''
def num(v):
    try: f = float(v)
    except (TypeError, ValueError): return None
    return None if f <= -50 else f
def stations():
    out = {}
    for ln in hub('typ01/url/stn_inf.php', inf='AWS').splitlines():
        if not ln.strip() or ln.startswith('#'): continue
        t = ln.split()
        try: s, lon, lat = int(t[0]), float(t[1]), float(t[2])
        except (ValueError, IndexError): continue
        if not (BB['lon0'] <= lon <= BB['lon1'] and BB['lat0'] <= lat <= BB['lat1']): continue
        ko = [x for x in t if re.search('[가-힣]', x)]
        r = {'stn': s, 'name': ko[0] if ko else str(s), 'lon': lon, 'lat': lat}
        try: r['ht'] = float(t[4]); r['hwd'] = float(t[5])
        except (ValueError, IndexError): pass
        out[s] = r
    return out
def snap(tm, keep):
    rows = []
    for ln in hub('typ01/cgi-bin/url/nph-aws2_min', tm2=tm, stn=0, disp=1, help=0).splitlines():
        if not ln.strip() or ln.startswith('#'): continue
        t = [x.strip() for x in ln.split(',')]
        if len(t) < 18: continue
        try: s = int(t[1])
        except ValueError: continue
        if s not in keep: continue
        rows.append([t[0], s, num(t[6]), num(t[7]), num(t[2]), num(t[3]), num(t[4]), num(t[5]), num(t[8])])
    return tm, rows
def main(year, mon, start, end, outdir):
    os.makedirs(outdir, exist_ok=True)
    st = {}
    for i in range(4):
        st = stations()
        if st: break
        time.sleep(20)
    if not st:
        fb = 'data/aws/snap/aws_stations.json'
        if os.path.exists(fb): st = {int(k): v for k, v in json.load(open(fb)).items()}; print('station list from repo', flush=True)
    if not st: raise SystemExit('no station list')
    print('stations in box', len(st), flush=True)
    json.dump(st, open(os.path.join(outdir, 'aws_stations.json'), 'w'), ensure_ascii=False)
    s = max(dt.date(year, mon, 1), start)
    e = min(dt.date(year + (mon == 12), mon % 12 + 1, 1) - dt.timedelta(days=1), end)
    tms = []; d = dt.datetime.combine(s, dt.time())
    while d.date() <= e: tms.append(d.strftime('%Y%m%d%H%M')); d += dt.timedelta(hours=1)
    t0 = time.time(); allrows = []; empty = 0
    with ThreadPoolExecutor(int(os.environ.get("NTH","10"))) as ex:
        for i, (tm, rows) in enumerate(ex.map(lambda x: snap(x, st), tms)):
            if not rows: empty += 1
            allrows += rows
            if i % 100 == 0: print(f'  {tm} {i+1}/{len(tms)} rows {len(allrows)} {time.time()-t0:.0f}s', flush=True)
    path = os.path.join(outdir, f'awsH_{year}{mon:02d}.csv.gz')
    with gzip.open(path, 'wt', newline='') as f:
        w = csv.writer(f); w.writerow(['TM', 'STN', 'WD10', 'WS10', 'WD1', 'WS1', 'WDS', 'WSS', 'TA']); w.writerows(allrows)
    print(f'{path}: {len(allrows)} rows, hours {len(tms)}, empty {empty}, {time.time()-t0:.0f}s', flush=True)
if __name__ == '__main__':
    main(int(sys.argv[1]), int(sys.argv[2]), dt.date.fromisoformat(sys.argv[3]), dt.date.fromisoformat(sys.argv[4]), sys.argv[5])
