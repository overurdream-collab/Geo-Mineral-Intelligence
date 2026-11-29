import json, pathlib
import requests, numpy as np, rasterio
from rasterio.windows import from_bounds
from rasterio.warp import transform_bounds, reproject, Resampling
from rasterio.transform import xy
out=pathlib.Path("output"); out.mkdir(exist_ok=True)
from pyproj import Transformer
lon,lat=Transformer.from_crs(32638,4326,always_xy=True).transform(332717,1776770)
bbox=[lon-.03,lat-.03,lon+.03,lat+.03]
url="https://earth-search.aws.element84.com/v1/search"
features=[]
for year in (2024,2025,2026):
    for start,end in (("01-01","03-31"),("04-01","06-30"),("07-01","09-30"),("10-01","11-29")):
        r=requests.post(url,json={"collections":["sentinel-2-l2a"],"bbox":bbox,"datetime":f"{year}-{start}T00:00:00Z/{year}-{end}T23:59:59Z","query":{"eo:cloud_cover":{"lt":30}},"limit":8},timeout=60)
        r.raise_for_status()
        candidates=sorted(r.json()["features"],key=lambda f:f["properties"].get("eo:cloud_cover",100))
        features.extend(candidates[:3])
assert features, "No scenes"
errors=[]
scenes=[]
stack={"iron_proxy":[],"swir_proxy":[]}
seen=set()
from rasterio.transform import from_origin
from pyproj import Transformer
x,y=Transformer.from_crs(4326,32638,always_xy=True).transform(lon,lat)
tr=from_origin(x-3300,y+3300,20,20); crs="EPSG:32638"; h=wid=330
dem_url="https://copernicus-dem-30m.s3.amazonaws.com/Copernicus_DSM_COG_10_N16_00_E043_00_DEM/Copernicus_DSM_COG_10_N16_00_E043_00_DEM.tif"
z=np.full((h,wid),np.nan,dtype="float32")
with rasterio.open(dem_url) as src: reproject(rasterio.band(src,1),z,dst_transform=tr,dst_crs=crs,dst_nodata=np.nan,resampling=Resampling.bilinear)
dy,dx=np.gradient(z,20)

for f in features:
    try:
        a=f["assets"]
        day=f["properties"]["datetime"][:10]
        if day in seen: continue
        bands={}
        for k in ["blue","red","nir","swir16","swir22","scl"]:
            with rasterio.open(a[k]["href"]) as src:
                d=np.full((h,wid),np.nan,dtype="float32")
                reproject(rasterio.band(src,1),d,dst_transform=tr,dst_crs=crs,dst_nodata=np.nan,resampling=Resampling.nearest if k=="scl" else Resampling.bilinear)
                if k!="scl":
                    meta=a[k].get("raster:bands",[{}])[0]
                    d=d*meta.get("scale",1)+meta.get("offset",0)
                bands[k]=d
        valid=np.isin(bands["scl"],[4,5]) & (bands["blue"]>0) & (bands["swir22"]>0)
        ndvi=(bands["nir"]-bands["red"])/(bands["nir"]+bands["red"]+1e-9)
        valid &= (ndvi<.25) & (bands["blue"]>.02) & (bands["red"]>.02) & (bands["swir22"]>.05) & (bands["swir16"]>.05)
        props=f["properties"]
        az=np.radians(props["view:sun_azimuth"]); el=np.radians(props["view:sun_elevation"])
        illumination=(np.sin(el)-dx*np.sin(az)*np.cos(el)+dy*np.cos(az)*np.cos(el))/np.sqrt(1+dx*dx+dy*dy)
        valid &= illumination>.35
        if valid.mean()<.05: raise ValueError("Insufficient clear nonvegetated pixels")
        for name,data in {"iron_proxy":bands["red"]/bands["blue"],"swir_proxy":bands["swir16"]/bands["swir22"]}.items():
            stack[name].append(np.where(valid & np.isfinite(data),data,np.nan).astype("float32"))
        scenes.append({"id":f["id"],"date":day,"valid_fraction":float(valid.mean())})
        seen.add(day)
        if len(scenes)>=36: break
    except Exception as e:
        errors.append(str(e)); print(f["id"],str(e))
assert len(scenes)>=3, f"Only {len(scenes)} usable scenes: {errors}"
def save(name,data):
    with rasterio.open(out/(name+".tif"),"w",driver="GTiff",height=h,width=wid,count=1,dtype="float32",crs=crs,transform=tr,nodata=np.nan) as dst: dst.write(data.astype("float32"),1)
summary={"reference_holes":{},"scenes":scenes,"errors":errors,"method":"Multi-date median, minimum three valid observations per cell; illumination and reflectance masks; not mineral identification","indices":{}}
for name,items in stack.items():
    arr=np.stack(items); count=np.isfinite(arr).sum(axis=0)
    med=np.nanmedian(arr,axis=0); med[count<3]=np.nan
    mad=np.nanmedian(np.abs(arr-med),axis=0)
    save(name+"_median",med); save(name+"_mad",mad); save(name+"_count",count)
    assert np.isfinite(med).any(), "No repeated valid observations"
    rr,cc=np.indices((h,wid))
    local={str(radius):float(np.isfinite(med)[(rr-165)**2+(cc-165)**2<=(radius/20)**2].mean()) for radius in (250,500,1000)}
    for hole,(e,n,kind) in {"RDH020":(332717,1776770,"intercept"),"RDH057A":(332711,1776508,"intercept"),"RDH063A":(332905,1776501,"intercept"),"RDH031":(332811,1776881,"no_significant_intercept"),"RDH041":(332264,1776800,"no_significant_intercept")}.items():
        c,r=~tr*(e,n)
        mask=(rr+.5-r)**2+(cc+.5-c)**2<=(100/20)**2
        vals=med[mask];good=vals[np.isfinite(vals)]
        summary["reference_holes"].setdefault(hole,{"type":kind,"easting":e,"northing":n})[name]={"coverage":float(len(good)/len(vals)),"median":float(np.median(good)) if len(good) else None,"p90":float(np.percentile(good,90)) if len(good) else None}
    summary["indices"][name]={"local_coverage":local,"coverage":float(np.isfinite(med).mean()),"p95":float(np.nanpercentile(med,95)),"center":float(med[165,165]) if np.isfinite(med[165,165]) else None}
(out/"hariga_summary.json").write_text(json.dumps(summary,indent=2))
print(json.dumps(summary,indent=2))
