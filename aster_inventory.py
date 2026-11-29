import requests,json,pathlib
out=pathlib.Path("output");out.mkdir(exist_ok=True)
url="https://cmr.earthdata.nasa.gov/search/granules.json"
params={"short_name":"AST_07XT","bounding_box":"43.698965,15.759106,43.758965,15.819106","temporal":"2000-01-01T00:00:00Z,2008-03-31T23:59:59Z","page_size":100}
r=requests.get(url,params=params,timeout=90);r.raise_for_status()
entries=r.json()["feed"]["entry"]
result={"query":params,"hits":r.headers.get("CMR-Hits"),"returned":len(entries),"granules":[{"id":e.get("id"),"title":e.get("title"),"time":e.get("time_start"),"links":[l.get("href") for l in e.get("links",[]) if l.get("href")]} for e in entries],"warning":"Metadata inventory only; reflectance files not downloaded or analyzed"}
(out/"aster_inventory.json").write_text(json.dumps(result,indent=2))
print(json.dumps({k:v for k,v in result.items() if k!="granules"}))
assert entries,"No historical ASTER granules found"
