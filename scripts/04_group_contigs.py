#!/usr/bin/env python3
"""Consolidate the 79 eligible contigs into components by pairwise overlap.

Eligibility is a mean MAPQ 20 depth above 10. Overlap edges use BLAST's
integer qcovs for the shorter sequence (>=85) and the larger of the
highest-bitscore HSP identities in the two search directions (>=95). This is an
operational identity criterion rather than average nucleotide identity across
the overlap. Terminal tiling uses the separate settings below.

Usage: 04_group_contigs.py <contig_catalogue.tsv> <dna_best_hits.tsv>
       <rna_best_hits.tsv> <selected_contigs.tsv> <contigs.fasta>
       <all_vs_all.blastn.tsv> <outdir>
"""
import csv, re, sys
from collections import defaultdict, deque
from pathlib import Path

if len(sys.argv) != 8:
    raise SystemExit(
        "usage: 04_group_contigs.py <contig_catalogue.tsv> <dna_best_hits.tsv> "
        "<rna_best_hits.tsv> <selected_contigs.tsv> <contigs.fasta> "
        "<all_vs_all.blastn.tsv> <outdir>")
ROLES, DNA_BLAST, RNA_BLAST, MAPPING, FASTA, AVA, WORK = (Path(a) for a in sys.argv[1:8])

# Operational grouping: integer BLAST qcovs of the shorter contig >=85 and
# the best-HSP identity calculation described above >=95, across all pairs.
EDGE_COV, EDGE_ID = 85.0, 95.0
CONTAINED_COV = 90.0   # shorter sequence at >=90% qcovs is contained, adding nothing
# Terminal tiling: one genome split between the two assemblers, sharing a short
# but unambiguous terminal overlap. This is not containment: each member extends
# the other at one end. The tiling overlap must exceed the largest assembly
# k-mer (127 nt); a shorter match can be a De Bruijn graph branch and does not
# establish contiguity.
TILE_MIN_ALN, TILE_MIN_ID, TILE_TERM_SLACK = 128, 99.0, 30

rc_table = str.maketrans("ACGTNRYKMSWBDHVacgtn", "TGCANYRMKSWVHDBtgcan")
def revcomp(s): return s.translate(rc_table)[::-1]
def read_tsv(p):
    with p.open(encoding="utf-8", newline="") as h: return list(csv.DictReader(h, delimiter="\t"))
def slug(v): return re.sub(r"[^A-Za-z0-9]+", "_", v).strip("_")[:64]
def visible(v): return re.sub("node", "Contig", v, flags=re.IGNORECASE)
def clean_acc(v):
    m = re.search(r"\|(?:gb|ref|dbj|emb|tpg|tpe|tpd)\|([^|]+)\|", v or "", re.IGNORECASE)
    return m.group(1) if m else (v or "")
def is_dna(e): return "densovirus" in e.lower() or "circovirus" in e.lower()

def read_fasta(p):
    rec, name, buf = {}, None, []
    for line in p.open(encoding="utf-8"):
        line = line.strip()
        if not line: continue
        if line.startswith(">"):
            if name: rec[name] = "".join(buf).upper()
            name, buf = line[1:].split()[0], []
        else: buf.append(line)
    if name: rec[name] = "".join(buf).upper()
    return rec

roles = [r for r in read_tsv(ROLES)
         if r["assembly_strategy"] in {"DNA_primary_SPAdes_cov5", "RNA_oriented_rnaviralSPAdes"}
         and float(r["mean_depth_mapq20"]) > 10]
if len(roles) != 79:
    raise SystemExit("expected 79 eligible contigs and found %d" % len(roles))
by_id = {r["contig_id"]: r for r in roles}
L = {cid: int(r["length_nt"]) for cid, r in by_id.items()}

dna_hits = {r["contig_id"]: clean_acc(r["top_accession"]) for r in read_tsv(DNA_BLAST)}
rna_hits = {r["qseqid"]: clean_acc(r["saccver"]) for r in read_tsv(RNA_BLAST)}
for cid, r in by_id.items():
    r["reference_accession"] = (dna_hits if r["assembly_strategy"] == "DNA_primary_SPAdes_cov5" else rna_hits).get(cid, "")
    if not r["reference_accession"]: raise SystemExit("missing BLASTN accession for %s" % cid)

sub_by_contig = {r["contig_id"]: r["submission_seqid"] for r in read_tsv(MAPPING)}
seqs = read_fasta(FASTA)

# terminal tiling: scan individual HSPs
tiles = {}
for row in csv.reader(AVA.open(encoding="utf-8"), delimiter="\t"):
    q, s = row[0], row[1]
    if q == s or q not in L or s not in L: continue
    pid, aln = float(row[2]), int(row[3])
    qs, qe, ss, se = int(row[6]), int(row[7]), int(row[8]), int(row[9])
    if aln < TILE_MIN_ALN or pid < TILE_MIN_ID: continue
    if aln >= 0.9 * min(L[q], L[s]): continue           # containment, handled separately
    q3 = qe >= L[q] - TILE_TERM_SLACK; q5 = qs <= TILE_TERM_SLACK
    slo, shi = min(ss, se), max(ss, se)
    s3 = shi >= L[s] - TILE_TERM_SLACK; s5 = slo <= TILE_TERM_SLACK
    if not ((q3 or q5) and (s3 or s5)): continue        # must reach a terminus in both
    if (q3 and q5) or (s3 and s5): continue             # HSP spans a whole sequence
    k = frozenset((q, s))
    if k not in tiles or aln > tiles[k][0]:
        tiles[k] = (aln, pid, se < ss)

# directional qcovs per pair; BLAST reports the union of the query HSPs
directional = {}
for row in csv.reader(AVA.open(encoding="utf-8"), delimiter="\t"):
    q, s = row[0], row[1]
    if q == s or q not in L or s not in L: continue
    pid, bits, qcovs = float(row[2]), float(row[11]), float(row[12])
    ss, se = int(row[8]), int(row[9])
    cur = directional.get((q, s))
    if cur is None or bits > cur[1]:
        directional[(q, s)] = (pid, bits, qcovs, se < ss)

edges, edge_info = [], {}
for (q, s) in list(directional):
    k = frozenset((q, s))
    if k in edge_info: continue
    a, b = tuple(k)
    short = a if L[a] <= L[b] else b
    long_ = b if short == a else a
    hits = [directional[x] for x in ((a, b), (b, a)) if x in directional]
    sh = directional.get((short, long_))
    cov = sh[2] if sh else 0.0
    pid = max(h[0] for h in hits)
    flipped = (sh or hits[0])[3]
    keep = cov >= EDGE_COV and pid >= EDGE_ID
    edge_info[k] = (pid, cov, cov, flipped, keep)
    if keep: edges.append((a, b))

def build(edge_list):
    par = {c: c for c in L}
    def find(x):
        while par[x] != x: par[x] = par[par[x]]; x = par[x]
        return x
    for a, b in edge_list: par[find(a)] = find(b)
    comp = defaultdict(list)
    for c in L: comp[find(c)].append(c)
    return sorted(comp.values(), key=lambda c: (-max(L[x] for x in c), sorted(c)[0]))

# Step 1: components under the operational 85/95 rule.
components = build(edges)
# Step 2: terminal tiling between representatives only. Applied to arbitrary
# contigs it over-merges: an internal fragment of another record can match at
# 100% over a short conserved region (Contig_1016 against Contig_3134, 127 nt
# at 100%, where Contig_1016 is a 90.8% variant of the whole Contig_281 genome).
reps1 = {max(c, key=lambda x: (L[x], x)) for c in components}
tile_edges, tiled_pairs = [], {}
for k, (aln_t, pid_t, flip_t) in tiles.items():
    a, b = tuple(k)
    if a not in reps1 or b not in reps1: continue
    if k in edge_info and edge_info[k][4]: continue
    if k in edge_info and edge_info[k][1] >= 50.0: continue   # variants, not tiling
    cov_t = 100.0 * aln_t / min(L[a], L[b])
    edge_info[k] = (pid_t, cov_t, cov_t, flip_t, True)
    tile_edges.append((a, b))
    tiled_pairs[k] = aln_t
if tile_edges:
    edges += tile_edges
    components = build(edges)
print("tiling_edges_between_representatives=%d" % len(tile_edges))

adj = defaultdict(list)
for a, b in edges: adj[a].append(b); adj[b].append(a)

WORK.mkdir(parents=True, exist_ok=True)
inputs_dir = WORK / "consensus_inputs"; inputs_dir.mkdir(exist_ok=True)
selection_rows, member_rows, tile_notes = [], [], {}

for idx, members in enumerate(components, start=1):
    rep = max(members, key=lambda c: (L[c], c))
    # orientation by spanning tree rooted at the representative
    flip = {rep: False}; q = deque([rep])
    while q:
        cur = q.popleft()
        for nxt in adj[cur]:
            if nxt in flip: continue
            flip[nxt] = flip[cur] ^ edge_info[frozenset((cur, nxt))][3]
            q.append(nxt)
    entity, acc = by_id[rep]["entity"], by_id[rep]["reference_accession"]
    virus_id = "GRP%02d_%s" % (idx, slug(acc))
    consensus_id = "Contig_consensus_grp_%02d_%s" % (idx, slug(acc))

    kept = [rep]
    for m in sorted(members, key=lambda c: (-L[c], c)):
        if m == rep: continue
        k = frozenset((rep, m))
        if k in edge_info and edge_info[k][4]:
            pid, cov, _, _, _ = edge_info[k]
            self_cov = directional[(m, rep)][2] if (m, rep) in directional else cov
            role = "dropped_contained" if self_cov >= CONTAINED_COV else "merged_extends"
        else:
            pid = cov = self_cov = 0.0
            role = "merged_extends"   # linked indirectly: enters the alignment
        if role == "merged_extends": kept.append(m)
        member_rows.append(dict(virus_id=virus_id, representative=visible(rep),
            contig_id=visible(m), length_nt=L[m], role=role,
            identity_vs_rep="%.3f" % pid, coverage_shorter_percent="%.3f" % cov,
            self_coverage_percent="%.3f" % self_cov,
            reverse_complemented="yes" if flip.get(m) else "no",
            reference_accession_own=by_id[m]["reference_accession"],
            entity_own=by_id[m]["entity"]))
    member_rows.append(dict(virus_id=virus_id, representative=visible(rep),
        contig_id=visible(rep), length_nt=L[rep], role="representative",
        identity_vs_rep="", coverage_shorter_percent="", self_coverage_percent="",
        reverse_complemented="no", reference_accession_own=acc, entity_own=entity))

    def norm(m):
        sid = sub_by_contig.get(m)
        if not sid or sid not in seqs: raise SystemExit("sequence unavailable for %s" % m)
        return sid, (revcomp(seqs[sid]) if flip.get(m) else seqs[sid])

    # Terminal tiling pair: joined on the exact overlap. A global aligner is
    # unsuitable here because the two members share only their termini (MAFFT
    # spread a 1259-nt contig inside a 3946-nt one and the consensus grew 15 nt).
    joined = None
    if len(kept) == 2:
        k2 = frozenset((kept[0], kept[1]))
        if k2 in tiled_pairs:
            (sidA, sA), (sidB, sB) = norm(kept[0]), norm(kept[1])
            n0 = tiled_pairs[k2]
            # The termini still carry the 25-nt tag, so the overlap is not an
            # exact suffix/prefix but is offset. Search the offset at both ends
            # (SLACK) and discard the remaining tag at the junction.
            SLACK = 40
            # The overlap is not necessarily 100% identical (GRP13 is 99.436%
            # on the raw contigs), so 1% mismatch is tolerated.
            tol = max(2, n0 // 100)
            def mism(a, b, cap):
                c = 0
                for i in range(len(a)):
                    if a[i] != b[i]:
                        c += 1
                        if c > cap: return c
                return c
            def try_join(x, y, lbl):
                best = None
                for oy in range(SLACK + 1):
                    blk = y[oy:oy + n0]
                    if len(blk) < n0: continue
                    for ox in range(SLACK + 1):
                        end = len(x) - ox
                        if end - n0 < 0: continue
                        d = mism(x[end - n0:end], blk, tol)
                        if d <= tol and (best is None or d < best[0]):
                            best = (d, x[:end] + y[oy + n0:], "%s_off%d_%d_mm%d" % (lbl, ox, oy, d))
                return None if best is None else (best[1], n0, best[2])
            joined = try_join(sA, sB, "A3_B5") or try_join(sB, sA, "B3_A5")
            if joined is None:
                raise SystemExit("no exact tiling overlap found in %s" % virus_id)
            tile_notes[virus_id] = "junta_terminal_%s_overlap_%d_nt" % (joined[2], joined[1])

    fasta_path = inputs_dir / ("%s.fasta" % virus_id)
    with fasta_path.open("w", encoding="utf-8") as h:
        if joined is not None:
            h.write(">BASE__%s__%s\n" % (sub_by_contig[rep], "+".join(visible(m) for m in kept)))
            for st in range(0, len(joined[0]), 80): h.write(joined[0][st:st+80] + "\n")
        else:
            for i, m in enumerate(kept):
                sid, seq = norm(m)
                h.write(">%s__%s__%s\n" % ("BASE" if i == 0 else "ALT%02d" % i, sid, visible(m)))
                for st in range(0, len(seq), 80): h.write(seq[st:st+80] + "\n")

    selection_rows.append(dict(virus_id=virus_id, consensus_id=consensus_id,
        reference_accession=acc, entity=entity,
        viral_genome="DNA virus" if is_dna(entity) else "RNA virus",
        base_contig_id=visible(rep), base_contig_id_internal=rep,
        base_assembly=by_id[rep]["assembly_strategy"], base_quality=by_id[rep]["mapping_quality"],
        base_length_nt=L[rep], base_mean_depth_mapq20=by_id[rep]["mean_depth_mapq20"],
        component_size=len(members), source_contigs_n=len(kept),
        source_contigs=",".join(visible(m) for m in kept),
        dropped_contained=",".join(visible(m) for m in members if m not in kept),
        tiling_note=tile_notes.get(virus_id, ""),
        input_fasta=str(fasta_path)))

for name, rows in (("selection_preconsensus.tsv", selection_rows), ("component_members.tsv", member_rows)):
    with (WORK / name).open("w", encoding="utf-8", newline="") as h:
        w = csv.DictWriter(h, fieldnames=rows[0].keys(), delimiter="\t", lineterminator="\n")
        w.writeheader(); w.writerows(rows)

assert sum(len(c) for c in components) == 79, "components do not cover the 79 contigs"
assert len({x for c in components for x in c}) == 79, "contig in more than one component"
assert len(selection_rows) == len(components)
print("eligible_contigs=%d" % len(roles))
print("edges_kept=%d (inverted=%d)" % (len(edges), sum(1 for k,(p,a,c,f,keep) in edge_info.items() if keep and f)))
print("components=%d" % len(components))
print("multi_member_components=%d" % sum(1 for c in components if len(c) > 1))
print("dropped_contained=%d" % sum(1 for r in member_rows if r["role"] == "dropped_contained"))
print("merged_extends=%d" % sum(1 for r in member_rows if r["role"] == "merged_extends"))
print("reverse_complemented=%d" % sum(1 for r in member_rows if r["reverse_complemented"] == "yes"))
print("self-check ok")
