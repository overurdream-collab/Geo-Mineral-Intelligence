import json, pathlib
import requests, numpy as np, rasterio
from rasterio.windows import from_bounds
from rasterio.warp import transform_bounds, reproject, Resampling
from rasterio.transform import xy
out=pathlib.Path("output"); out.mkdir(exist_ok=True)
lon,lat=43.728965,15.789106
bbox=[lon-.03,lat-.03,lon+.03,lat+.03]
url="https://earth-search.aws.element84.com/v1/search"
r=requests.post(url,json={"collections":["sentinel-2-l2a"],"bbox":bbox,"datetime":"2024-01-01T00:00:00Z/2026-11-29T23:59:59Z","query":{"eo:cloud_cover":{"lt":15}},"limit":30},timeout=60)
r.raise_for_status()
features=r.json()["features"]
assert features, "No scenes"
errors=[]
for f in features:
    try:
        a=f["assets"]
        with rasterio.open(a["swir22"]["href"]) as src:
            b=transform_bounds("EPSG:4326",src.crs,*bbox)
            w=from_bounds(*b,src.transform).round_offsets().round_lengths()
            w=w.intersection(rasterio.windows.Window(0,0,src.width,src.height))
            tr=src.window_transform(w); crs=src.crs
            h,wid=int(w.height),int(w.width)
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
        valid &= ndvi<.25
        if valid.mean()<.3: raise ValueError("Insufficient clear nonvegetated pixels")
        summary={"scene":f["id"],"datetime":f["properties"]["datetime"],"valid_fraction":float(valid.mean()),"bbox":bbox,"warning":"Spectral proxies only, not gold detection; no terrain correction or multi-date validation yet","indices":{}}
        for name,data in {"iron_proxy":bands["red"]/bands["blue"],"swir_proxy":bands["swir16"]/bands["swir22"]}.items():
            data=np.where(valid & np.isfinite(data),data,np.nan).astype("float32")
            with rasterio.open(out/(name+".tif"),"w",driver="GTiff",height=h,width=wid,count=1,dtype="float32",crs=crs,transform=tr,nodata=np.nan) as dst: dst.write(data,1)
            summary["indices"][name]={"p50":float(np.nanpercentile(data,50)),"p95":float(np.nanpercentile(data,95))}
        (out/"summary.json").write_text(json.dumps(summary,indent=2))
        print(json.dumps(summary,indent=2))
        break
    except Exception as e:
        errors.append(str(e)); print(f["id"],str(e))
else:
    (out/"errors.json").write_text(json.dumps(errors))
    raise RuntimeError("All candidate scenes failed")
