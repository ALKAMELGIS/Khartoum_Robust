# Daily gap-filled night light (VNP46A2-type product, VIIRS on NOAA-20) from NASA GIBS: two map tiles cover Greater Khartoum
import urllib.request, os, datetime as dt, time
from concurrent.futures import ThreadPoolExecutor
O='/home/claude/khartoum/v4/tiles150/'; L='VIIRS_NOAA20_GapFilled_BRDF_Corrected_DayNightBand_Radiance'
days=[dt.date(y,m,d).isoformat() for y in range(2019,2027) for m in range(1,13) for d in (2,5,8,11,14,17,20,23,26,28)]; days=[d for d in days if d<='2026-12-22']
def get(d):
    f=O+d+'.png'
    if os.path.exists(f): return 1
    for k in range(4):
        try:
            b=urllib.request.urlopen(f'https://gibs.earthdata.nasa.gov/wmts/epsg3857/best/{L}/default/{d}/GoogleMapsCompatible_Level8/8/116/150.png',timeout=40).read(); open(f,'wb').write(b); return 1
        except urllib.error.HTTPError as e:
            if e.code==404: return 0
            time.sleep(2*k+1)
        except Exception: time.sleep(2*k+1)
    return 0
with ThreadPoolExecutor(6) as p: r=list(p.map(get,days))
print(sum(r),'of',len(days),[d for d,q in zip(days,r) if not q])
