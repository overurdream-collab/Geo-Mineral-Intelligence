import requests,json,pathlib
out=pathlib.Path("output");out.mkdir(exist_ok=True)
bbox="43.698965,15.759106,43.758965,15.819106"
result={}
for name in ("EMITL2BMIN","EMITL2ARFL"):
    try:
        r=requests.get("https://cmr.earthdata.nasa.gov/search/granules.json",params={"short_name":name,"bounding_box":bbox,"page_size":100},timeout=60);r.raise_for_status()
        entries=r.json()["feed"]["entry"]
        result[name]={"hits":r.headers.get("CMR-Hits"),"entries":[{"id":e.get("id"),"title":e.get("title"),"time":e.get("time_start"),"links":[l["href"] for l in e.get("links",[]) if "href" in l]} for e in entries]}
        for e in result[name]["entries"][:2]:
            for link in [u for u in e["links"] if u.startswith("https://") and u.split("?")[0].endswith(".nc")][:2]:
                try:
                    with requests.get(link,headers={"Range":"bytes=0-15"},stream=True,timeout=30,allow_redirects=False) as p:
                        e.setdefault("access_tests",[]).append({"url":link,"status":p.status_code,"content_type":p.headers.get("Content-Type")})
                except requests.RequestException as exc:e.setdefault("access_tests",[]).append({"error":type(exc).__name__})
    except Exception as exc:result[name]={"error":type(exc).__name__}
(out/"emit_inventory.json").write_text(json.dumps(result,indent=2))
print(json.dumps({k:{"hits":v.get("hits"),"error":v.get("error"),"access":[e.get("access_tests",[]) for e in v.get("entries",[])[:2]]} for k,v in result.items()},indent=2))
assert any("hits" in v for v in result.values()),"No successful catalog queries"
