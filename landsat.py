import json,pathlib
import requests,numpy as np,rasterio
from rasterio.warp import reproject,Resampling
from rasterio.transform import from_origin
from pyproj import Transformer
out=pathlib.Path("output");out.mkdir(exist_ok=True)
lon,lat=43.728965,15.789106
x,y=Transformer.from_crs(4326,32638,always_xy=True).transform(lon,lat)
n=220;tr=from_origin(x-3300,y+3300,30,30);crs="EPSG:32638"
points={"O":[15.789106,43.728965],"N6":[15.791667,43.729011],"B":[15.790545,43.712433],"D":[15.794169,43.713904],"E":[15.793630,43.714468],"A":[15.780931,43.737510],"C":[15.786895,43.737287]}
url="https://planetarycomputer.microsoft.com/api/stac/v1/search"
features=[]
for year in (2024,2025,2026):
    for start,end in (("01-01","03-31"),("04-01","06-30"),("07-01","09-30"),("10-01","11-29")):
        r=requests.post(url,json={"collections":["landsat-c2-l2"],"bbox":[lon-.032,lat-.032,lon+.032,lat+.032],"datetime":f"{year}-{start}T00:00:00Z/{year}-{end}T23:59:59Z","query":{"eo:cloud_cover":{"lt":30}},"limit":20},timeout=60);r.raise_for_status()
        candidates=[f for f in r.json()["features"] if f["properties"].get("platform") in ("landsat-8","landsat-9")]
        features.extend(sorted(candidates,key=lambda f:f["properties"].get("eo:cloud_cover",100))[:2])
def read(href,nearest=False):
    d=np.full((n,n),np.nan,dtype="float32")
    with rasterio.open(href) as src:
        reproject(rasterio.band(src,1),d,dst_crs=crs,dst_transform=tr,dst_nodata=np.nan,resampling=Resampling.nearest if nearest else Resampling.bilinear)
    return d
dem="https://copernicus-dem-30m.s3.amazonaws.com/Copernicus_DSM_COG_10_N15_00_E043_00_DEM/Copernicus_DSM_COG_10_N15_00_E043_00_DEM.tif"
z=read(dem);dy,dx=np.gradient(z,30)
stack={"iron":[],"swir":[]}; scenes=[];errors=[];seen=set()
for f in features:
    try:
        day=f["properties"]["datetime"][:10]
        if day in seen:continue
        sign=requests.get("https://planetarycomputer.microsoft.com/api/sas/v1/sign",params={"href":f["assets"]["blue"]["href"]},timeout=30);sign.raise_for_status()
        token=sign.json()["href"].split("?",1)[1]
        a=f["assets"]
        bands={}
        for k in ("blue","red","nir08","swir16","swir22","qa_pixel","qa_radsat"):
            href=a[k]["href"]
            d=read(href+"?"+token, k.startswith("qa_"))
            if not k.startswith("qa_"):
                m=a[k].get("raster:bands",[{}])[0]
                d=d*m.get("scale",.0000275)+m.get("offset",-.2)
            bands[k]=d
        q=np.nan_to_num(bands["qa_pixel"],nan=255).astype("uint16")
        valid=((q&63)==0)&((q&128)==0)&(bands["qa_radsat"]==0)
        ndvi=(bands["nir08"]-bands["red"])/(bands["nir08"]+bands["red"]+1e-9)
        p=f["properties"];az=np.radians(p["view:sun_azimuth"]);el=np.radians(p["view:sun_elevation"])
        illum=(np.sin(el)-dx*np.sin(az)*np.cos(el)+dy*np.cos(az)*np.cos(el))/np.sqrt(1+dx*dx+dy*dy)
        valid &= (ndvi<.25)&(bands["blue"]>.02)&(bands["red"]>.02)&(bands["swir22"]>.05)&(bands["swir16"]>.05)&(illum>.35)
        if valid.mean()<.05:raise ValueError("Too few valid pixels")
        for name,data in {"iron":bands["red"]/bands["blue"],"swir":bands["swir16"]/bands["swir22"]}.items():
            stack[name].append(np.where(valid,data,np.nan).astype("float32"))
        scenes.append({"id":f["id"],"date":day,"coverage":float(valid.mean())});seen.add(day)
    except Exception as e:
        # Never print signed URLs.
        errors.append({"id":f["id"],"type":type(e).__name__})
summary={"scenes":scenes,"errors":errors,"points":{},"warning":"Cross-sensor spectral proxy comparison, not mineral or gold detection."}
(out/"landsat_summary.json").write_text(json.dumps(summary,indent=2))
assert len(scenes)>=3, "Insufficient usable Landsat scenes"
def save(name,data):
    with rasterio.open(out/(name+".tif"),"w",driver="GTiff",height=n,width=n,count=1,dtype="float32",crs=crs,transform=tr,nodata=np.nan) as dst:dst.write(data.astype("float32"),1)
meds={};counts={}
for k,items in stack.items():
    arr=np.stack(items);count=np.isfinite(arr).sum(0);med=np.nanmedian(arr,axis=0);med[count<3]=np.nan
    meds[k]=med;counts[k]=count;save(k+"_median",med);save(k+"_count",count)
joint=(meds["iron"]>=np.nanpercentile(meds["iron"],90))&(meds["swir"]>=np.nanpercentile(meds["swir"],90))
rr,cc=np.indices((n,n));tf=Transformer.from_crs(4326,32638,always_xy=True)
for k,(la,lo) in points.items():
    xx,yy=tf.transform(lo,la);c,row=~tr*(xx,yy);mask=(rr+.5-row)**2+(cc+.5-c)**2<=(100/30)**2
    summary["points"][k]={"coverage":float(np.isfinite(meds["iron"])[mask].mean()),"joint_cells":int(joint[mask].sum()),"total_cells":int(mask.sum())}
summary["coverage"]=float(np.isfinite(meds["iron"]).mean())
save("joint",joint)
(out/"landsat_summary.json").write_text(json.dumps(summary,indent=2));print(json.dumps(summary,indent=2))
