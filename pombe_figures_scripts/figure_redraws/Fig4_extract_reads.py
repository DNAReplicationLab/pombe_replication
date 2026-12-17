"""Extract the per-thymidine BrdU calls of the four Figure 4B molecules from the IDS_65 mod.bam.
usage: python Fig4_extract_reads.py <mod.bam> <out.npz> <out_meta.json>   (needs pysam)
Positions are pysam reference positions (0-based) of every thymidine carrying a BrdU call; ml is the 0-255 probability."""
import sys, json
import numpy as np, pysam
BAM, OUT, META = sys.argv[1:4]
READS = ["fe381ba4-e800-4441-9b02-0d84fd5c1cc6", "5081ecbb-dba7-4209-af97-a773782e2120",
         "e6ce34c5-9d50-414b-8a8b-cdfbf1d72d14", "6e1cb823-56ef-4f23-ad46-b1295cd193d4"]
out, meta = {}, {}
with pysam.AlignmentFile(BAM) as b:
    for a in b.fetch("chrII", 2130000, 2205000):
        if a.query_name not in READS or a.is_secondary or a.is_supplementary:
            continue
        mb = a.modified_bases
        assert len(mb) == 1, mb.keys()
        qpos_ml = list(mb.values())[0]
        ref = dict(a.get_aligned_pairs(matches_only=True))
        pm = sorted((ref[q], m) for q, m in qpos_ml if q in ref)
        out[a.query_name + "_pos"] = np.array([x[0] for x in pm], dtype=np.int64)
        out[a.query_name + "_ml"] = np.array([x[1] for x in pm], dtype=np.int16)
        meta[a.query_name] = dict(contig=a.reference_name, start=a.reference_start, end=a.reference_end, rev=a.is_reverse)
assert len(meta) == 4, meta.keys()
np.savez_compressed(OUT, **out)
json.dump(meta, open(META, "w"), indent=1)
