"""Exact frozen-input parsing functions; no Tomtom invocation or new significance calculation."""
from pathlib import Path
import csv,hashlib,io,json,math,re
import numpy as np
SPECIES={"arabidopsis":"Arabidopsis thaliana","maize":"Zea mays","wheat":"Triticum aestivum"}
def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def matrix(ppm):
    p = np.asarray(ppm, dtype=float)
    require(p.ndim == 2 and p.shape[1] == 4 and len(p) > 0, "Invalid PPM shape")
    require(np.isfinite(p).all() and (p >= 0).all(), "Invalid PPM values")
    require(np.allclose(p.sum(axis=1), 1, atol=1e-4, rtol=0), "PPM rows not normalized within decimal tolerance")
    return p / p.sum(axis=1, keepdims=True)


def read_tsv(path):
    lines = []
    for line in path.read_text(encoding="utf-8-sig").splitlines():
        if not line.strip():
            continue
        if line.lstrip().startswith("#"):
            if "Query_ID\t" in line:
                line = line.lstrip("# ")
            else:
                continue
        lines.append(line)
    require(bool(lines), f"Missing TSV header: {path}")
    rows = list(csv.DictReader(io.StringIO("\n".join(lines)), delimiter="\t"))
    return [{re.sub(r"[ -]", "_", key.strip().lower()): value for key, value in row.items()} for row in rows]


def parse_meme(path):
    lines = path.read_text(encoding="utf-8-sig").splitlines()
    records, i = {}, 0
    while i < len(lines):
        if not lines[i].startswith("MOTIF "):
            i += 1
            continue
        parts = lines[i].split(maxsplit=2)
        identifier, name = parts[1], parts[2] if len(parts) > 2 else parts[1]
        require(identifier not in records, f"Duplicate reference ID {identifier}")
        i += 1
        while i < len(lines) and not lines[i].startswith("letter-probability matrix:"):
            i += 1
        require(i < len(lines), f"Missing PPM for {identifier}")
        width = int(re.search(r"\bw\s*=\s*(\d+)", lines[i]).group(1))
        ppm = [[float(x) for x in line.split()] for line in lines[i + 1:i + 1 + width]]
        require(len(ppm) == width, f"Truncated reference {identifier}")
        matrix(ppm)
        records[identifier] = dict(name=name, width=width, ppm=ppm)
        i += width + 1
    require(bool(records), "Reference MEME file has no motifs")
    return records


def prepare(args):
    catalogue = json.loads(args.catalogue.read_text(encoding="utf-8-sig"))
    queries, aliases = [], {}
    for motif in catalogue["motifs"]:
        q = dict(motif)
        q["query_id"] = q["catalogue_id"]
        q["query_ppm"] = matrix(q["ppm"]).tolist()
        q["query_width"] = len(q["query_ppm"])
        require(q["query_width"] == q["width"], f"Query width mismatch: {q['query_id']}")
        require(q["species"] in SPECIES, "Unknown query species")
        require(q["contribution_sign"] in ("positive", "negative"), "Unknown contribution sign")
        require(int(q["n_seqlets"]) > 0, "Query support must be positive")
        q["references"] = []
        for identifier in set((q["query_id"], q["motif_id"])):
            require(identifier not in aliases, f"Conflicting query alias {identifier}")
            aliases[identifier] = q
        queries.append(q)
    queries.sort(key=lambda q: (list(SPECIES).index(q["species"]), q["contribution_sign"] != "positive",
                               int(re.search(r"(\d+)$", q["query_id"]).group(1))))
    references = parse_meme(args.reference_meme)
    metadata = {row["matrix_id"]: row for row in read_tsv(args.reference_metadata)}

    def hits(path):
        found = {}
        for row in read_tsv(path):
            require(row["query_id"] in aliases, f"Unknown Tomtom query {row['query_id']}")
            row = dict(row, query_id=aliases[row["query_id"]]["query_id"])
            key = row["query_id"], row["target_id"]
            require(key not in found, f"Duplicate query/target pair {key}")
            qval = float(row["q_value"])
            require(math.isfinite(qval) and qval >= 0, f"Invalid q value {key}")
            found[key] = row
        return found

    all_hits, supplied = hits(args.tomtom_all), hits(args.significant_matches)
    filtered = {key: row for key, row in all_hits.items()
                if float(row["q_value"]) < .05 and int(row["overlap"]) >= 6}
    require(set(filtered) == set(supplied), "Significant table differs from q<0.05 and overlap>=6 selection of full Tomtom output")
    flat, audit = [], []
    for key, row in filtered.items():
        other = supplied[key]
        for field in ("optimal_offset", "overlap", "orientation"):
            require(row[field] == other[field], f"Significant/all tables differ: {key} {field}")
        for field in ("q_value", "p_value", "e_value"):
            require(float(row[field]) == float(other[field]), f"Significant/all tables differ: {key} {field}")
        query, target = aliases[key[0]], references[key[1]]
        meta = metadata[key[1]]
        require(target["name"] == meta.get("meme_name", meta["name"]), f"Reference name mismatch {key[1]}")
        start = -int(row["optimal_offset"])
        orientation = row["orientation"]
        require(orientation in ("+", "-"), f"Invalid orientation {key}")
        original = matrix(target["ppm"])
        aligned = original if orientation == "+" else original[::-1, ::-1]
        end = start + len(aligned)
        overlap = max(0, min(query["query_width"], end) - max(0, start))
        require(overlap == int(row["overlap"]), f"Tomtom offset/orientation overlap mismatch {key}")
        require(overlap >= 6, f"Too short overlap {key}")
        ref = dict(target_id=key[1], tf_name=meta["name"], target_species=meta["species"],
                   target_class=meta["class"], target_family=meta["family"],
                   q_value=float(row["q_value"]), q_value_raw=row["q_value"],
                   p_value=float(row["p_value"]), e_value=float(row["e_value"]),
                   orientation=orientation, optimal_offset=int(row["optimal_offset"]),
                   target_start=start, target_end=end, target_width=len(aligned), overlap=overlap,
                   query_coverage=overlap / query["query_width"], target_coverage=overlap / len(aligned),
                   target_ppm_original=target["ppm"], target_ppm_aligned=aligned.tolist(),
                   reference_url=meta.get("matrix_url", ""))
        query["references"].append(ref)
        flat.append(dict(query_id=query["query_id"], motif_id=query["motif_id"], species=query["species"],
                         contribution_sign=query["contribution_sign"], supporting_seqlets=query["n_seqlets"],
                         query_width=query["query_width"], query_consensus=query["consensus"], **ref))
        audit.append(dict(query_id=key[0], target_id=key[1],
                          orientation_offset_overlap_verified=True, full_reference_preserved=True,
                          full_target_width=len(aligned), target_start=start, target_end=end,
                          overlap=overlap, q_value=float(row["q_value"])))
    for query in queries:
        query["references"].sort(key=lambda r: (r["q_value"], r["p_value"], r["target_id"]))
    rank = {q["query_id"]: i for i, q in enumerate(queries)}
    flat.sort(key=lambda r: (rank[r["query_id"]], r["q_value"], r["p_value"], r["target_id"]))
    inputs = dict(catalogue=args.catalogue, tomtom_all=args.tomtom_all,
                  significant_matches=args.significant_matches, reference_meme=args.reference_meme,
                  reference_metadata=args.reference_metadata)
    data = dict(schema="groseq_dynamic_jaspar_alignment_v1", queries=queries,
                n_queries=len(queries), n_matched_queries=sum(bool(q["references"]) for q in queries),
                n_significant_pairs=len(flat), n_reference_profiles=len(references),
                selection="q < 0.05 and actual overlap >= 6 bp; no recomputation of Tomtom statistics",
                coordinate_rule="Query start=0; target start=-Optimal_offset; '-' reverse-complements full target PPM",
                main_selection="One best significant target per query: q, then p, then target ID; unmatched queries retained",
                full_selection="All significant query-target pairs; complete matrices retained",
                sources={key: dict(path=str(path.resolve()), sha256=sha(path)) for key, path in inputs.items()})
    return data, flat, audit
