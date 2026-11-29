import pathlib,requests,json,fitz,hashlib
out=pathlib.Path("output");out.mkdir(exist_ok=True)
urls=["https://isprs-annals.copernicus.org/articles/IV-4-W4/63/2017/isprs-annals-IV-4-W4-63-2017.pdf","https://www.isprs.org/proceedings/IV-4-W4/63/isprs-annals-IV-4-W4-63-2017.pdf","https://isprs-annals.copernicus.org/articles/IV-4-W4/63/2017/isprs-annals-IV-4-W4-63-2017.pdf?download=1"]
attempts=[]
for url in urls:
    try:
        r=requests.get(url,timeout=60,headers={"User-Agent":"Geological research / PDF retrieval"})
        attempts.append({"url":url,"status":r.status_code,"bytes":len(r.content)})
        r.raise_for_status()
        if not r.content.startswith(b"%PDF"):continue
        doc=fitz.open(stream=r.content,filetype="pdf")
        matches=[i for i,p in enumerate(doc) if "Figure 20" in p.get_text() or "Fig. 20" in p.get_text()]
        if not matches:matches=[min(7,len(doc)-1)]
        (out/"source.pdf").write_bytes(r.content)
        for i in matches:
            doc[i].get_pixmap(matrix=fitz.Matrix(3,3)).save(out/f"page_{i+1}.png")
            (out/f"page_{i+1}.txt").write_text(doc[i].get_text())
        result={"url":url,"sha256":hashlib.sha256(r.content).hexdigest(),"pages":len(doc),"rendered_pages":[i+1 for i in matches],"attempts":attempts}
        (out/"provenance.json").write_text(json.dumps(result,indent=2));print(json.dumps(result));break
    except Exception as e:attempts.append({"url":url,"error":type(e).__name__})
else:
    (out/"provenance.json").write_text(json.dumps(attempts,indent=2));raise RuntimeError("No valid source PDF")
