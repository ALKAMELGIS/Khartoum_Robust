# Builds data/khartoum.json, the raster PNGs, the monthly NASA night-light frames and the vector layers of the map
import numpy as np, pandas as pd, geopandas as gpd, json, glob, re, sys, importlib.util, rasterio, rasterio.features as rf
from rasterio.transform import from_origin, from_bounds
from rasterio.warp import reproject, Resampling
from PIL import Image
from shapely.geometry import box, mapping
from shapely import set_precision
B='/home/claude/khartoum/'; D=B+'data/'; V=B+'v3/out/'; N4=B+'v4/'; S='/home/claude/khartoum_robust/data/'; MX=(420240,1700900,485940,1759400)
sp=importlib.util.spec_from_file_location('sim',B+'v3/scripts/02_sim.py'); m=importlib.util.module_from_spec(sp); sp.loader.exec_module(m)
R=20037508.342789; n=2*R/256; TB=(-R+150*n,R-117*n,-R+152*n,R-116*n); U30=from_origin(414090,1763580,30,30)
fr=gpd.GeoSeries([box(*MX).segmentize(500)],crs=32636); F3=fr.to_crs(3857).iloc[0]; x0,y0,x1,y1=F3.bounds
wgs=lambda g:gpd.GeoSeries([g],crs=3857).to_crs(4326).iloc[0]
def bb(b): a=wgs(box(*b)).bounds; return [round(float(v),6) for v in a]
hexrgb=lambda c:tuple(int(c[i:i+2],16) for i in(1,3,5))
def ramp(stops,k=64): s=np.array([hexrgb(c) for c in stops],float); q=np.linspace(0,len(s)-1,k); i=np.minimum(q.astype(int),len(s)-2); f=(q-i)[:,None]; return (s[i]*(1-f)+s[i+1]*f).round().astype('u1')
def png(path,idx,pal,alpha):
    # palette image: index 0 is transparent
    im=Image.fromarray(idx.astype('u1'),'P'); im.putpalette([0,0,0]+[int(v) for c in pal for v in c]); im.save(path,transparency=bytes([0]+list(alpha)),optimize=True)
loc=gpd.read_file(D+'localities.gpkg').to_crs(32636); loc['geometry']=loc.intersection(fr.iloc[0]); NMS=dict(zip(['Jebel Awlia','Um Bada','Bahri','Sharg An Neel','Karrari','Um Durman','Khartoum'],[['Jebel Aulia','جبل أولياء'],['Umbadda','أم بدة'],['Bahri','بحري'],['Sharg an-Nil','شرق النيل'],['Karari','كرري'],['Omdurman','أم درمان'],['Khartoum','الخرطوم']])); LN=loc.adm2_name.tolist(); area=loc.geometry.union_all()
CAT=dict(rasters=[],vectors=[])
# ---------- target grid for the static rasters: web Mercator over the study area
RES=60; W=int((x1-x0)/RES); Hh=int((y1-y0)/RES); GT=from_bounds(x0,y0,x1,y1,W,Hh); BB=bb((x0,y0,x1,y1)); inside=rf.rasterize([(gpd.GeoSeries([area],crs=32636).to_crs(3857).iloc[0],1)],(Hh,W),transform=GT)==1
def warp(a,t,rs,nod=np.nan,crs=32636,gt=GT,sh=(Hh,W)):
    o=np.full(sh,nod,'f4'); reproject(a.astype('f4'),o,src_transform=t,src_crs=crs,dst_transform=gt,dst_crs=3857,resampling=rs,src_nodata=np.nan,dst_nodata=nod); return o
def cont(id,g,en,ar,den,dar,a,lo,hi,stops,lab,unit,log=False,fade=0):
    f=(lambda v:np.log(np.maximum(v,1e-6))) if log else (lambda v:v); q=np.clip((f(a)-f(lo))/(f(hi)-f(lo)),0,1); idx=np.where(np.isfinite(a)&inside,1+np.round(np.nan_to_num(q)*63),0); al=[int(255*min(1,i/fade)) if fade else 255 for i in range(64)]
    png(S+f'layers/{id}.png',idx,ramp(stops),al); CAT['rasters'].append(dict(id=id,g=g,en=en,ar=ar,den=den,dar=dar,src=f'layers/{id}.png',b=BB,kind='c',stops=stops,lab=lab,unit=unit))
def cls(id,g,en,ar,den,dar,a,C):
    idx=np.zeros((Hh,W)); 
    for i,(k,c,e,r) in enumerate(C,1): idx[(a==k)&inside]=i
    png(S+f'layers/{id}.png',idx,[hexrgb(c) for _,c,_,_ in C],[255]*len(C)); CAT['rasters'].append(dict(id=id,g=g,en=en,ar=ar,den=den,dar=dar,src=f'layers/{id}.png',b=BB,kind='k',cls=[dict(c=c,en=e,ar=r) for _,c,e,r in C]))
# ---------- night-time light
r=rasterio.open(D+'gee/ntl3.tif'); P=[warp(np.where(np.isfinite(x),x,np.nan),r.transform,Resampling.bilinear) for x in r.read()]; NS=['#1b1740','#42358f','#f42f95','#ffd166','#fffbe6']; UN='nW cm⁻² sr⁻¹'
for id,a,en,ar,den,dar in(('ntl_pre',P[0],'Before the war','قبل الحرب','Median light, Jan 2022 – Mar 2023','وسيط الإضاءة، يناير 2022 – مارس 2023'),('ntl_low',P[1],'Lowest point of the war','أدنى مستوى أثناء الحرب','Median light, Mar 2024 – Feb 2025','وسيط الإضاءة، مارس 2024 – فبراير 2025'),('ntl_now',P[2],'Latest year','السنة الأخيرة','Median light, Oct 2025 – Sep 2026','وسيط الإضاءة، أكتوبر 2025 – سبتمبر 2026')):
    cont(id,'night',en,ar,den,dar,a,.5,60,NS,['0.5','60'],UN,log=True,fade=14)
pre=np.where(P[0]>=1,P[0],np.nan); l=(1-P[1]/pre)*100; q=(1-P[2]/pre)*100; LS=['#fde8c8','#f7a45c','#e0301e','#6b0d3c']
cont('nloss_low','night','Light lost at the lowest point','الإضاءة المفقودة عند أدنى مستوى','Share of pre-war light missing in 2024–25','نسبة ما فُقد من إضاءة ما قبل الحرب في 2024–2025',l,0,100,LS,['0%','100%'],'%',fade=8)
cont('nloss_now','night','Light still lost now','الإضاءة المفقودة حتى الآن','Share of pre-war light still missing in 2025–26. Used in the ranking.','نسبة ما لم يعد من إضاءة ما قبل الحرب في 2025–2026. تُستخدم في الترتيب.',q,0,100,LS,['0%','100%'],'%',fade=8)
cont('nrec','night','Light regained since the lowest point','الإضاءة المستعادة منذ أدنى مستوى','Points of pre-war light that came back','النقاط المئوية المستعادة من إضاءة ما قبل الحرب',l-q,0,60,['#16324a','#1f78b4','#4cc3b0','#d9f59b'],['0','60'],'pts',fade=10)
k=np.where(~np.isfinite(pre),0,np.where((l<25)&(q<25),1,np.where(q<25,2,np.where(l-q>=10,3,4))))
NC=[(1,'#8fa3ad','Little change','تغيّر محدود'),(2,'#4cc3b0','Dropped, now back','انخفضت ثم عادت'),(3,'#ffd166','Partly back','عادت جزئيًا'),(4,'#c2185b','Still dark','ما زالت مظلمة')]
cls('nclass','night','Recovery class','فئة التعافي','Back: less than 25% missing now. Partly back: at least 10 points regained.','عادت: أقل من 25% مفقود الآن. جزئيًا: استعادت 10 نقاط على الأقل.',k,NC); print('recovery classes km2',{e:round(float(((k==i)&inside).sum())*(RES*np.cos(np.radians(15.6)))**2/1e6,0) for i,_,e,_ in NC})
# monthly frames from the NASA daily product
s=open(N4+'out/cm_v1.3.xml').read(); E=[(int(a),float(re.findall(r'[\d.]+',v)[0])) for a,v in re.findall(r'<ColorMapEntry rgb="(\d+),\d+,\d+" transparent="false" sourceValue="([^"]+)"',s)]; lut=np.full(256,np.nan)
for i,(a,v) in enumerate(E): lut[a]=(v+E[i+1][1])/2 if i+1<len(E) else v
fs=sorted(glob.glob(N4+'tiles/*.png')); A=[]
for f in fs: a=np.hstack([np.array(Image.open(q).convert('RGBA')) for q in (f.replace('tiles/','tiles150/'),f)]); g=lut[a[...,0]].astype('f4'); g[(a[...,3]==0)|(a[...,0]!=a[...,1])]=np.nan; A.append(g)
A=np.array(A); mon=np.array([f[-14:-7] for f in fs]); MO=sorted(set(mon)); M=np.array([np.nanmedian(A[mon==q],0) for q in MO])
c0,c1=int((x0-TB[0])/(n/256)),int(np.ceil((x1-TB[0])/(n/256))); r0,r1=int((TB[3]-y1)/(n/256)),int(np.ceil((TB[3]-y0)/(n/256))); px=n/256; FB=(TB[0]+c0*px,TB[3]-r1*px,TB[0]+c1*px,TB[3]-r0*px); M=M[:,r0:r1,c0:c1]; ft=from_bounds(*FB,c1-c0,r1-r0); fin=rf.rasterize([(gpd.GeoSeries([area],crs=32636).to_crs(3857).iloc[0],1)],M.shape[1:],transform=ft,all_touched=True)==1
for q,a in zip(MO,M): v=np.clip(np.log(np.maximum(a,1e-6)/.5)/np.log(38.2/.5),0,1); png(S+f'ntl/{q}.png',np.where(np.isfinite(a)&fin,1+np.round(np.nan_to_num(v)*63),0),ramp(NS),[int(255*i/14) if a_ else 255 for i,a_ in zip(range(64),[1]*14+[0]*50)])
st=np.load(D+'settled_pub.npy').astype('f4'); sm=np.nan_to_num(warp(st,U30,Resampling.average,gt=ft,sh=M.shape[1:]))>.3; L3=loc.to_crs(3857); ser={}; g=pd.read_csv(D+'gee/ntl.csv'); g=g[g.cf_cvg>3]; cor={}
for nme,geo in zip(LN,L3.geometry): z=(rf.rasterize([(geo,1)],M.shape[1:],transform=ft)==1)&sm; v=pd.Series(np.nanmean(M[:,z],1),index=MO); ser[nme]=v; cor[nme]=float(pd.concat([v,g[g.n==nme].set_index('d').avg_rad],axis=1).dropna().corr().iloc[0,1])
allv=pd.Series(np.nanmean(M[:,sm],1),index=MO); print('NASA vs monthly composites r',{k_:round(v,2) for k_,v in cor.items()}); ix={k_:(v/v[[q for q in MO if q[:4]=='2022']].median()*100).round(1).tolist() for k_,v in ser.items()}
night=dict(months=MO,b=bb(FB),idx=[ix[k_] for k_ in LN],rad=[ser[k_].round(2).tolist() for k_ in LN],all=allv.round(2).tolist(),r=[round(min(cor.values()),2),round(max(cor.values()),2)]); print('index end',{k_:ix[k_][-1] for k_ in LN},'min',{k_:min(ix[k_]) for k_ in LN})
# ---------- other rasters (no fine radar layer: radar is published by 1 km cell only)
L=np.load(D+'base.npz')['L']; a=np.load(D+'assess.npz'); U=np.load(D+'Upub.npy'); BL=['#dbe9f6','#9ecae1','#4292c6','#1b5fa8','#0b3c78']
def pop(id,key,en,ar,den,dar): 
    p=a[key]; h,w=p.shape; b=3; q=p[:h//b*b,:w//b*b].reshape(h//b,b,w//b,b).sum((1,3))/.81; q=np.where(q>=1,q,np.nan); cont(id,'people',en,ar,den,dar,warp(q,from_origin(414090,1763580,90,90),Resampling.nearest),1,250,['#d6c9f0','#a98bd6','#7a4fb5','#42358f'],['1','250'],'/ha',log=True)
pop('pop_pre','p0','Residents before the war','السكان قبل الحرب','People per hectare, 2018 projection spread over buildings','نسمة لكل هكتار، إسقاط 2018 موزعًا على المباني'); pop('pop_24','p1','Residents in the 2024 dataset','السكان في بيانات 2024','People per hectare, United Nations dataset for 2024','نسمة لكل هكتار، بيانات الأمم المتحدة لعام 2024')
ac=np.load(D+'access.npz'); G=np.full((L.shape[0]//3+1,L.shape[1]//3+1),np.nan); t90=from_origin(414090,1763580,90,90)
def gr(v): z=G.copy(); z[ac['yy'],ac['xx']]=v; return warp(z,t90,Resampling.nearest)
cont('walk','serv','Walk to mapped primary care','المشي إلى أقرب مركز صحي مسجّل','Street distance. It assumes that every mapped centre works.','المسافة على الشوارع، بافتراض أن كل المراكز المسجّلة تعمل.',gr(ac['d_primary_health']/1000),0,5,['#2e9d3a','#f6c500','#f39021','#e0301e'],['0 km','5 km'],'km')
cls('serv','serv','Daily services within 1.2 km','الخدمات اليومية ضمن 1.2 كم','Of five: primary care, school, market, bus stop, park','من خمس: مركز صحي، مدرسة، سوق، موقف حافلات، حديقة',gr(ac['idx']),[(i,c,str(i),str(i)) for i,c in enumerate(['#7d3c2a','#e0301e','#f39021','#f6c500','#8cc43f','#2e9d3a'])])
cls('landuse','land','Land use, 2026','استخدام الأراضي، 2026','From building footprints and OpenStreetMap. Institutional land takes the surrounding class.','من بصمات المباني وخرائط الشارع المفتوحة. تأخذ الأراضي المؤسسية فئة ما حولها.',warp(np.where(U==12,15,U),U30,Resampling.nearest),[(4,'#a2338f','Residential, dense','سكني كثيف'),(5,'#dba9d0','Residential, low density','سكني منخفض الكثافة'),(6,'#5b4bb0','Mixed residential and commercial','سكني وتجاري مختلط'),(7,'#f42f95','Commercial and markets','تجاري وأسواق'),(8,'#8f7c6d','Industrial','صناعي'),(9,'#f2a600','Education','تعليم'),(10,'#ec4647','Health','صحة'),(3,'#1f8f5f','Parks','حدائق'),(2,'#7fbf8e','Farmland and vegetation','زراعة وغطاء نباتي'),(14,'#c9b56a','Subdivided, not built','مخطط غير مبني')])
cls('lulc','land','Land cover, 2026','الغطاء الأرضي، 2026','Landsat classification','تصنيف صور لاندسات',warp(np.load(D+'lulc.npz')['y2026'],U30,Resampling.nearest),[(3,'#a2338f','Built','مبني'),(2,'#2f9e6e','Vegetation','غطاء نباتي'),(4,'#8d8468','Bare or open','أرض مكشوفة'),(1,'#3d8bd9','Water','مياه')])
cls('flood','water','Flood hazard','خطر الفيضان','Height above the river, calibrated on the flood of September 2020','الارتفاع فوق النهر، مُعايَر على فيضان سبتمبر 2020',warp(np.where((np.load(D+'plan1.npz')['hz']>0)&(U!=1),np.load(D+'plan1.npz')['hz'],0),U30,Resampling.nearest),[(3,'#1b4fa8','Very high','مرتفع جدًا'),(2,'#3f8fa6','High','مرتفع'),(1,'#a6d5e3','Moderate','متوسط')])
# ---------- hexagons
H=gpd.read_file(V+'prob.gpkg'); ag=gpd.read_file(V+'agree.gpkg').set_index('id'); rng=np.random.default_rng(11); h=np.zeros(len(H))
for i in range(400):
    w=rng.random(m.nex)<rng.uniform(.18,1); ho=rng.random(m.T.shape[1])<rng.uniform(.36,1); al=rng.random(m.nl); pc=m.p1+al[m.cl]*(m.p0-m.p1); Ph=m.P1+al[m.loc]*(m.P0-m.P1); un=(m.G@(pc*((m.ET@w.astype('f4'))<.5)))/Ph; h+=(un+np.minimum(m.T[int(rng.integers(4))][ho].min(0),30)/30)/2/400
rr=[m.D['rank','wide'],m.D['rank','light'],m.D['rank','ev'],m.rk(h),m.rk((m.P0+m.P1)/2),m.rk(m.FL)]; o=pd.Index(H['id']); f2=lambda v,d=2:None if v is None or not np.isfinite(v) else round(float(v),d); inH=dict(zip(NMS,range(7)))
nr=[np.array([np.nan]*len(H)) for _ in range(3)]; u=H.to_crs(3857); zz=rf.rasterize(zip(u.geometry,range(1,len(H)+1)),(Hh,W),transform=GT)
for b in range(3): ok=np.isfinite(P[b])&(zz>0); nr[b]=np.bincount(zz[ok],P[b][ok],len(H)+1)[1:]/np.maximum(np.bincount(zz[ok],minlength=len(H)+1)[1:],1)
w4=H.to_crs(4326); hx=[]
for i,t in enumerate(H.itertuples()):
    g=[[round(a_,5),round(b_,5)] for a_,b_ in w4.geometry.iloc[i].exterior.coords]; A_=ag.loc[t.id] if t.id in ag.index else None
    hx.append(dict(g=g,z=LN.index(t.loc),a=int(round(t.P0)),c=int(round(t.P1)),r=f2(t.r_wide),l=f2(np.clip(t.light,0,1)),e=f2(t.ev),h=f2(h[i]),f=f2(t.flood),n=[f2(nr[b][i],1) for b in range(3)],p=f2(t.p),b=f2(t.p_bounded),s=[f2(t.p_radar),f2(t.p_light),f2(t.p_events)],v=int(t.survey),k=int(A_.nhot) if A_ is not None else -1,q=[f2(v[i],3) for v in rr]))
# stable areas: touching cells with a chance of 0.80 or more (weights within 50% of equal)
c=H[H.p_bounded>=.8].copy(); c['geometry']=c.buffer(5); u_=gpd.GeoDataFrame(geometry=[g_ for g_ in c.geometry.union_all().geoms],crs=32636); nb=gpd.read_file(D+'v.gpkg',layer='place'); print('clusters',len(u_)); c['cl']=[int(np.argmax([p_.contains(q_) for p_ in u_.geometry])) for q_ in c.geometry.centroid]
nx=eval(open(D+'nbh.txt').read()); nx=nx if isinstance(nx,list) else list(nx); np_=gpd.GeoSeries(gpd.points_from_xy([q_[1] for q_ in nx],[q_[2] for q_ in nx]),crs=4326).to_crs(32636); reg=[]
for i,gp in c.groupby('cl'):
    ct=gp.geometry.union_all().centroid; d=np_.distance(ct); cw=gpd.GeoSeries([ct],crs=32636).to_crs(4326).iloc[0]; wv=lambda col:float(np.average(gp[col],weights=gp.P0)); ii=[o.get_loc(v) for v in gp['id']]; reg.append(dict(cells=len(gp),ids=ii,xy=[round(cw.x,5),round(cw.y,5)],z=LN.index(gp['loc'].mode()[0]),near=nx[int(d.argmin())][0],nd=round(float(d.min())/1000,1),pop=int(round(gp.P0.sum())),pop24=int(round(gp.P1.sum())),p=round(float(gp.p_bounded.mean()),2),pf=round(float(gp.p.mean()),2),light=round(wv('light')*100),radar=round(wv('r_wide')*100) if gp.r_wide.notna().all() else None,care=round(float(np.average(h[ii],weights=gp.P0)),2),g=mapping(set_precision(gpd.GeoSeries([gp.geometry.union_all().buffer(-5)],crs=32636).to_crs(4326).iloc[0],1e-5))))
reg.sort(key=lambda q_:(-q_['pop'])); [q_.update(rank=i) for i,q_ in enumerate(reg,1)]; print([(q_['rank'],q_['cells'],q_['near'],q_['nd'],LN[q_['z']],q_['pop'],q_['p']) for q_ in reg])
j=[o.get_loc(v) for v in ag.index[ag.nhot==3]]; cu=H.iloc[j]; cw=gpd.GeoSeries([cu.geometry.union_all().centroid],crs=32636).to_crs(4326).iloc[0]
core=dict(ids=j,cells=len(j),xy=[round(cw.x,5),round(cw.y,5)],pop=int(cu.P0.sum()),pop24=int(cu.P1.sum()),light=round(float(np.average(cu.light,weights=cu.P0))*100),radar=round(float(np.average(cu.r_wide,weights=cu.P0))*100),p=round(float(cu.p_bounded.mean()),2),care=round(float(np.average(h[j],weights=cu.P0)),2),g=mapping(set_precision(gpd.GeoSeries([cu.buffer(5).union_all().buffer(-5)],crs=32636).to_crs(4326).iloc[0],1e-5))); print({k_:v for k_,v in core.items() if k_!='g'})
O=json.load(open(V+'regimes.json')); json.dump(dict(loc=dict(type='Feature',properties={},geometry=mapping(set_precision(gpd.GeoSeries([area.simplify(40)],crs=32636).to_crs(4326).iloc[0],1e-5))),loc_names=[NMS[k_] for k_ in LN],hex=hx,regions=reg,core=core,night=night,sens={k_:{g_:round(v[1]*100) for g_,v in O[k_]['sens'].items()} for k_ in('free','bounded')}),open(S+'khartoum.json','w'),ensure_ascii=False,separators=(',',':'))
# ---------- vectors
def vec(id,g,en,ar,gdf,s,cols=(),tol=0):
    q=gdf.to_crs(32636).copy()
    if tol: q['geometry']=q.simplify(tol)
    q=q.to_crs(4326)[list(cols)+['geometry']]; q['geometry']=set_precision(q.geometry.values,1e-5); q=q[~q.is_empty]; json.dump(json.loads(q.to_json(drop_id=True)),open(S+f'layers/{id}.geojson','w'),ensure_ascii=False,separators=(',',':')); CAT['vectors'].append(dict(id=id,g=g,en=en,ar=ar,src=f'layers/{id}.geojson',s=s,n=len(q)))
lo=gpd.GeoDataFrame(geometry=[loc.simplify(40).boundary.union_all().difference(fr.iloc[0].boundary.buffer(120))],crs=32636); vec('localities','admin','Locality boundaries','حدود المحليات',lo,dict(t='line',c='#8a95a0',w=1,dash='4 3'))   # without the edge of the study window
wa=(U==1)&(L>0); sh=[(g_,v) for g_,v in rf.shapes(wa.astype('u1'),mask=wa,transform=U30)]; from shapely.geometry import shape; wg=gpd.GeoDataFrame(geometry=[shape(g_) for g_,_ in sh],crs=32636); wg=wg[wg.area>1e5]; wg['geometry']=wg.intersection(fr.iloc[0]); vec('nile','water','Nile and open water','النيل والمياه المفتوحة',gpd.GeoDataFrame(geometry=[wg.union_all()],crs=32636),dict(t='poly',c='#3d8bd9',o=.75),(),35)
ne=np.load(D+'net.npz'); from shapely.geometry import LineString; from shapely.ops import linemerge
for id,cl_,en,ar,wd in(('roads',['trunk','primary'],'Trunk and primary roads','الطرق السريعة والرئيسية',1.3),('roads2',['secondary'],'Secondary roads','الطرق الثانوية',.7)):
    e_=np.isin(ne['cls'][ne['seg']],cl_); X=ne['xy']; ls=linemerge([LineString([X[a_],X[b_]]) for a_,b_ in zip(ne['u'][e_],ne['v'][e_]) if a_!=b_]); q=gpd.GeoDataFrame(geometry=[ls.intersection(fr.iloc[0])],crs=32636).explode(ignore_index=True); q=q[q.length>150]; vec(id,'infra',en,ar,gpd.GeoDataFrame(geometry=[q.union_all()],crs=32636),dict(t='line',c='#d6a55c' if id=='roads' else '#9a8a6c',w=wd),(),25)
exec(open(B+'v2/scripts/br.py').read()); vec('bridges','infra','Nile bridges','جسور النيل',gpd.GeoDataFrame(dict(name=[q_[0] for q_ in BR],status=['tested open or closed' if q_[3] else 'taken as open' for q_ in BR]),geometry=gpd.points_from_xy([q_[1] for q_ in BR],[q_[2] for q_ in BR]),crs=32636),dict(t='point',c='#f2a600',r=5),['name','status'])
si=gpd.read_file(V+'sites.gpkg'); si['share']=(si.freq_closed*100).round().astype(int); si['people']=(si.cover0/100).round().astype(int)*100; z=si[si.kind=='new']
vec('new80','care','New centre: chosen in 80% of runs or more','مركز جديد: يُختار في 80% من التجارب أو أكثر',z[z.freq_closed>=.8],dict(t='point',c='#f42f95',r=6),['share','people']); vec('new50','care','New centre: chosen in 50–79% of runs','مركز جديد: يُختار في 50–79% من التجارب',z[(z.freq_closed>=.5)&(z.freq_closed<.8)],dict(t='point',c='#f891b8',r=4.5),['share','people'])
z=si[(si.kind=='reopen')&(si.freq_closed>=.5)]; vec('reopen','care','Mapped centre to reopen first if closed','مركز مسجّل يُعاد فتحه أولًا إذا كان مغلقًا',z,dict(t='point',c='#3aa0ff',r=5),['share','people']); vec('fixed40','care','Fixed set of 40 new centres (95% of the best gain)','المجموعة الثابتة: 40 مركزًا جديدًا (95% من أفضل نتيجة)',si[si.expected>0],dict(t='ring',c='#ffd166',r=9),['share','people'])
vec('care','care','Mapped primary care centres','المراكز الصحية الأولية المسجّلة',si[si.kind=='reopen'],dict(t='point',c='#4cc3b0',r=2.6)); json.dump(CAT,open(S+'layers/layers.json','w'),ensure_ascii=False,separators=(',',':'))
