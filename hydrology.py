import pathlib,json
import numpy as np
import rasterio
from rasterio.warp import reproject, Resampling
from rasterio.transform import from_origin
from pyproj import Transformer
out=pathlib.Path("output"); out.mkdir(exist_ok=True)
url="https://copernicus-dem-30m.s3.amazonaws.com/Copernicus_DSM_COG_10_N15_00_E043_00_DEM/Copernicus_DSM_COG_10_N15_00_E043_00_DEM.tif"
x,y=Transformer.from_crs(4326,32638,always_xy=True).transform(43.728965,15.789106)
n=400; tr=from_origin(x-6000,y+6000,30,30)
z=np.full((n,n),np.nan,dtype="float32")
with rasterio.open(url) as src:
    reproject(rasterio.band(src,1),z,dst_crs="EPSG:32638",dst_transform=tr,dst_nodata=np.nan,resampling=Resampling.bilinear)
assert np.isfinite(z).all(), "DEM incomplete"
dy,dx=np.gradient(z,30)
slope=np.degrees(np.arctan(np.hypot(dx,dy)))
products={"elevation":z,"slope":slope}
for az in (45,135,225,315):
    a=np.radians(az)
    products["hillshade_"+str(az)]=np.clip((1-dx*np.sin(a)+dy*np.cos(a))/np.sqrt(2*(1+dx*dx+dy*dy)),0,1)
# Priority flood conditioning; epsilon ensures drainage over flats.
import heapq
filled=z.astype("float64").copy()
visited=np.zeros((n,n),bool)
heap=[]
for i in range(n):
    for rr,cc in [(0,i),(n-1,i),(i,0),(i,n-1)]:
        if not visited[rr,cc]:
            visited[rr,cc]=True; heapq.heappush(heap,(filled[rr,cc],rr,cc))
while heap:
    level,rr,cc=heapq.heappop(heap)
    for dr,dc in [(i,j) for i in (-1,0,1) for j in (-1,0,1) if i or j]:
        r2,c2=rr+dr,cc+dc
        if 0<=r2<n and 0<=c2<n and not visited[r2,c2]:
            visited[r2,c2]=True
            filled[r2,c2]=max(filled[r2,c2],level+0.0001)
            heapq.heappush(heap,(filled[r2,c2],r2,c2))
products["fill_depth"]=filled-z
products["conditioned_dem"]=filled

receiver=np.full(n*n,-1,dtype=int); best=np.zeros((n,n))
for dr,dc in [(i,j) for i in (-1,0,1) for j in (-1,0,1) if i or j]:
    neighbor=np.roll(filled,(-dr,-dc),axis=(0,1))
    drop=(filled-neighbor)/np.hypot(dr,dc)
    if dr<0: drop[0,:]=0
    if dr>0: drop[-1,:]=0
    if dc<0: drop[:,0]=0
    if dc>0: drop[:,-1]=0
    m=drop>best; best[m]=drop[m]
    ids=np.flatnonzero(m); receiver[ids]=ids+dr*n+dc
acc=np.ones(n*n,dtype=np.float64)
for i in np.argsort(filled.ravel())[::-1]:
    if receiver[i]>=0: acc[receiver[i]]+=acc[i]
products["conditioned_d8_accumulation_cells"]=acc.reshape(n,n)
for name,data in products.items():
    with rasterio.open(out/(name+".tif"),"w",driver="GTiff",height=n,width=n,count=1,dtype="float32",crs="EPSG:32638",transform=tr,nodata=np.nan) as dst: dst.write(data.astype("float32"),1)
summary={"source":url,"resolution_m":30,"elevation_min_m":float(z.min()),"elevation_max_m":float(z.max()),"warning":"Priority-flood conditioned D8 flow proxy; boundary truncation and uncertain sample outlet remain; no verified watershed."}
(out/"terrain_summary.json").write_text(json.dumps(summary,indent=2))
print(json.dumps(summary))
