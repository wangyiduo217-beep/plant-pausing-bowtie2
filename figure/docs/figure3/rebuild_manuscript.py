"""Rebuild the selected Figure 3 manuscript from exact SHA-bound DOCX parts.

Only the Python standard library is needed. This entry writes a new destination,
never edits selected references, and performs no scientific computation.
"""
from pathlib import Path
from datetime import datetime, timezone
import argparse, hashlib, json, zipfile

HERE=Path(__file__).resolve().parent
NAME="GROseq_DeepCRE_support60_TPJ_Methods_Results"

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output-dir",type=Path,required=True)
    a=p.parse_args()
    out=a.output_dir.resolve()
    reference=HERE/(NAME+".docx")
    manifest=json.loads((HERE/"source/docx_zip_manifest.json").read_text(encoding="utf-8"))
    assert sha(reference)==manifest["selected_docx_sha256"],"Selected reference changed"
    parts=HERE/"source/docx_parts"
    for row in manifest["members"]:
        member=(parts/row["name"]).resolve()
        assert member.is_relative_to(parts.resolve()) and sha(member)==row["sha256"]
        assert member.stat().st_size==row["bytes"]
    assert out != HERE and not out.is_relative_to(HERE/"source"),"Do not write into reference/source directories"
    out.mkdir(parents=True,exist_ok=True)
    targets=[out/(NAME+".docx"),out/(NAME+".txt"),out/"manuscript_rebuild_validation.json"]
    assert not any(t.exists() for t in targets),"Refuse to overwrite previous output"
    with zipfile.ZipFile(targets[0],"x") as target:
        for row in manifest["members"]:
            info=zipfile.ZipInfo(row["name"],date_time=tuple(row["date_time"]))
            for key in ("compress_type","create_system","create_version","extract_version","internal_attr","external_attr","flag_bits","volume"):
                setattr(info,key,row[key])
            info.comment=bytes.fromhex(row["comment_hex"])
            info.extra=bytes.fromhex(row["extra_hex"])
            target.writestr(info,(parts/row["name"]).read_bytes())
    with zipfile.ZipFile(reference) as old,zipfile.ZipFile(targets[0]) as new:
        assert old.namelist()==new.namelist()
        assert all(old.read(name)==new.read(name) for name in old.namelist())
    paragraphs=json.loads((HERE/"manuscript_paragraphs.json").read_text(encoding="utf-8"))
    data=("\n\n".join(paragraphs)+"\n").encode("utf-8")
    selected_txt=(HERE/(NAME+".txt")).read_bytes()
    if b"\r\n" in selected_txt:
        assert b"\r" not in selected_txt.replace(b"\r\n",b""),"Mixed/lone CR in selected text"
        data=data.replace(b"\n",b"\r\n")
    assert len(paragraphs)==manifest["body_paragraphs"] and data==selected_txt
    targets[1].write_bytes(data)
    report={"schema":"figure3_manuscript_reproduction_v1","completed_utc":datetime.now(timezone.utc).isoformat(),
        "status":"passed","DOCX_payloads_equal":len(manifest["members"]),"paragraphs_equal":len(paragraphs),"TXT_byte_identical":True,
        "DOCX_byte_identical":sha(targets[0])==sha(reference),"DOCX_sha256":sha(targets[0]),
        "source_DOCX_sha256":sha(reference),"scientific_computation_performed":False,
        "author_approval":"pending","new_visual_render_performed":False,
        "layout_basis":"All rebuilt XML/style/asset ZIP payloads equal the already rendered eight-page selected DOCX."}
    targets[2].write_text(json.dumps(report,ensure_ascii=False,indent=2)+"\n",encoding="utf-8")
    print(json.dumps(report))

if __name__=="__main__":main()
