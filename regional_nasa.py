import requests,json,pathlib
out=pathlib.Path("output");out.mkdir(exist_ok=True)
result={}
for name in ["AST_07XT","EMITL2BMIN","EMITL2ARFL"]:
    p={"short_name":name,"bounding_box":"43.70,15.70,43.80,15.80","page_size":100}
    if name=="AST_07XT":p["temporal"]="2000-01-01T00:00:00Z,2008-03-31T23:59:59Z"
    r=requests.get("https://cmr.earthdata.nasa.gov/search/granules.json",params=p,timeout=60);r.raise_for_status()
    entries=r.json()["feed"]["entry"]
    result[name]={"hits":r.headers.get("CMR-Hits"),"entries":[{"id":e.get("id"),"date":e.get("time_start"),"title":e.get("title"),"polygons":e.get("polygons"),"boxes":e.get("boxes"),"links":[l["href"] for l in e.get("links",[]) if "href" in l]} for e in entries]}
(out/"nasa_inventory.json").write_text(json.dumps(result,indent=2))
print(json.dumps({k:{"hits":v["hits"],"returned":len(v["entries"])} for k,v in result.items()}))
