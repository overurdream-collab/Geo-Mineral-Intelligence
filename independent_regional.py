import requests, pathlib, numpy as np, rasterio, json, gzip
from rasterio.warp import reproject,Resampling
from rasterio.transform import from_origin
from pyproj import Transformer
out=pathlib.Path("output");out.mkdir(exist_ok=True)
lon,lat=43.78,15.73
x,y=Transformer.from_crs(4326,32638,always_xy=True).transform(lon,lat)
n=400;tr=from_origin(x-6000,y+6000,30,30);crs="EPSG:32638"
def read(href):
    d=np.full((n,n),np.nan,dtype="float32")
    with rasterio.open(href) as src:
        reproject(rasterio.band(src,1),d,dst_transform=tr,dst_crs=crs,dst_nodata=np.nan,resampling=Resampling.bilinear)
    return d
def save(name,d):
    with rasterio.open(out/(name+".tif"),"w",driver="GTiff",height=n,width=n,count=1,dtype="float32",crs=crs,transform=tr,nodata=np.nan) as ds:ds.write(d.astype("float32"),1)
s={}
try:
    url="https://s3.amazonaws.com/elevation-tiles-prod/skadi/N15/N15E043.hgt.gz"
    r=requests.get(url,timeout=45);r.raise_for_status()
    p=pathlib.Path("N15E043.hgt");p.write_bytes(gzip.decompress(r.content))
    d=read(str(p));save("skadi_dem",d);s["dem"]={"url":url,"coverage":float(np.isfinite(d).mean()),"min":float(np.nanmin(d)),"max":float(np.nanmax(d))}
except Exception as e:s["dem_error"]=str(e)
url="https://planetarycomputer.microsoft.com/api/stac/v1/search"
try:
    q={"collections":["sentinel-1-rtc"],"bbox":[43.72,15.67,43.84,15.79],"datetime":"2024-01-01T00:00:00Z/2026-11-30T23:59:59Z","limit":100}
    r=requests.post(url,json=q,timeout=60);r.raise_for_status()
    fs=r.json()["features"];s["radar_catalog"]=len(fs)
    for direction in ["ascending","descending"]:
        stack=[];ids=[]
        for f in fs:
            if f["properties"].get("sat:orbit_state")!=direction:continue
            if "vv" not in f["assets"]:continue
            try:
                u=f["assets"]["vv"]["href"]
                sr=requests.get("https://planetarycomputer.microsoft.com/api/sas/v1/sign",params={"href":u},timeout=20);sr.raise_for_status()
                d=read(sr.json()["href"]);d[(d<=0)|(~np.isfinite(d))]=np.nan
                if np.isfinite(d).mean()<.7:continue
                stack.append(10*np.log10(d));ids.append(f["id"])
                if len(stack)>=5:break
            except Exception as e:print("radar asset error",type(e).__name__)
        if stack:
            m=np.nanmedian(stack,axis=0);save("radar_"+direction,m);s[direction]={"ids":ids,"coverage":float(np.isfinite(m).mean())}
except Exception as e:s["radar_error"]=str(e)
(out/"independent_summary.json").write_text(json.dumps(s,indent=2));print(json.dumps(s))
