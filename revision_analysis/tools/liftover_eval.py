#!/usr/bin/env python3
"""
Evaluasi liftover VCF (ARS-UCD1.2 -> ARS-UCD2.0) untuk data Bos indicus.

Sub-perintah (dipanggil oleh liftover_eval.sh):
  extract  VCF -> TSV ringkas (key, chr, pos, ref, alt, ac, an, gt)
  summary  hitung semua metrik dari file hasil join
  refcheck cek REF terhadap fasta (pakai .fai, tanpa samtools)
  overlap  bandingkan posisi/alel dengan VCF lain (Madura, banteng)
"""
import gzip, sys, os, argparse, collections, statistics

COMP = str.maketrans("ACGT", "TGCA")


def opn(f):
    return gzip.open(f, "rt") if f.endswith((".gz", ".bgz")) else open(f)


def info_dict(s):
    d = {}
    if s == ".":
        return d
    for kv in s.split(";"):
        if "=" in kv:
            k, v = kv.split("=", 1); d[k] = v
        else:
            d[kv] = True
    return d


def gt_compact(fields, fmt):
    """GT semua sampel tanpa pemisah, mis. '1|0' '0|1' -> '1001'. Alel '.' dipertahankan."""
    keys = fmt.split(":")
    gi = keys.index("GT") if "GT" in keys else 0
    out = []
    for s in fields:
        g = s.split(":")[gi]
        out.append(g.replace("|", "").replace("/", ""))
    return "".join(out)


def ac_an(info, gt):
    d = info_dict(info)
    if "AC" in d and "AN" in d:
        try:
            return sum(int(x) for x in d["AC"].split(",")), int(d["AN"])
        except ValueError:
            pass
    an = sum(1 for c in gt if c != ".")
    ac = sum(1 for c in gt if c not in "0.")
    return ac, an


# ----------------------------------------------------------------------------- extract
def cmd_extract(a):
    """key = ID asli (chr_pos_ref_alt di ARS-UCD1.2). Untuk file post, jika ada OriginalContig/OriginalStart
    (Picard WRITE_ORIGINAL_POSITION=true) dan ID '.', key dibangun dari situ."""
    out = open(a.out, "w")
    rank = 0
    for line in opn(a.vcf):
        if line[0] == "#":
            continue
        p = line.rstrip("\n").split("\t")
        chrom, pos, vid, ref, alt, flt, info = p[0], p[1], p[2], p[3], p[4], p[6], p[7]
        gt = gt_compact(p[9:], p[8]) if len(p) > 9 else ""
        d = info_dict(info)
        key = vid
        if key == "." or a.key == "original":
            oc, os_ = d.get("OriginalContig"), d.get("OriginalStart")
            if oc and os_:
                oref = ref
                if "SwappedAlleles" in d:   # REF/ALT ditukar oleh Picard
                    oref = alt
                key = f"{oc}_{os_}"  # tanpa alel; alel dicek terpisah
            elif key == ".":
                key = f"{chrom}_{pos}_{ref}_{alt}"
        ac, an = ac_an(info, gt)
        swapped = "1" if "SwappedAlleles" in d else "0"
        rank += 1
        out.write("\t".join([key, chrom, pos, ref, alt, str(ac), str(an), gt or ".", flt, swapped, str(rank)]) + "\n")
    out.close()


# ----------------------------------------------------------------------------- summary
def vtype(ref, alt):
    if "," in alt:
        return "multiallelic"
    if len(ref) == 1 and len(alt) == 1:
        return "SNP"
    return "indel"


def maf_class(ac, an, alt):
    if "," in alt or an == 0:
        return "multiallelic/NA"
    m = min(ac, an - ac) / an
    if m == 0:
        return "monomorphic"
    if m < 0.05:
        return "MAF<0.05"
    if m < 0.1:
        return "0.05-0.1"
    if m < 0.2:
        return "0.1-0.2"
    return "0.2-0.5"


def flipgt(g):
    return g.translate(str.maketrans("01", "10"))


def ambiguous(ref, alt):
    return {ref, alt} in ({"A", "T"}, {"C", "G"})


def cmd_summary(a):
    """
    Input  : joined.tsv  = key | pre(chr pos ref alt ac an gt flt swp rank) | post(...)  (diurutkan menurut posisi post)
             pre_only.tsv, rejected.tsv (opsional)
    Output : <out>_summary.tsv, <out>_per_chrom.tsv, <out>_by_maf.tsv, <out>_shift.tsv, <out>_problem_sites.tsv
    """
    S = collections.Counter()
    perchr = collections.defaultdict(collections.Counter)
    bymaf = collections.defaultdict(collections.Counter)
    shifts = collections.defaultdict(list)
    prob = open(a.out + "_problem_sites.tsv", "w")
    prob.write("key\tissue\tpre_chr\tpre_pos\tpre_ref\tpre_alt\tpost_chr\tpost_pos\tpost_ref\tpost_alt\n")
    nprob = collections.Counter()

    def P(issue, pre, post):
        nprob[issue] += 1
        if nprob[issue] <= a.max_problem:
            prob.write("\t".join([pre[0], issue] + pre[1:5] + post[1:5]) + "\n")

    # pre totals (semua varian asli) per kromosom / MAF
    for line in open(a.pre):
        k, c, pos, ref, alt, ac, an, gt, flt, swp, rk = line.rstrip("\n").split("\t")
        perchr[c]["pre"] += 1
        bymaf[maf_class(int(ac), int(an), alt)]["pre"] += 1
        S["pre_total"] += 1
        S["pre_" + vtype(ref, alt)] += 1

    last = {}            # per post-chr: rank pre terakhir (cek urutan)
    prev_post = None
    for line in open(a.joined):
        f = line.rstrip("\n").split("\t")
        pre = f[0:11]; post = [f[0]] + f[11:21]
        k = f[0]
        pc, pp, pr, pa, pac, pan, pg, _, _, prk = pre[1:11]
        qc, qp, qr, qa, qac, qan, qg, qflt, qswp, qrk = post[1:11]
        pp, qp, pac, pan, qac, qan = int(pp), int(qp), int(pac), int(pan), int(qac), int(qan)
        S["lifted"] += 1
        perchr[pc]["lifted"] += 1
        bymaf[maf_class(pac, pan, pa)]["lifted"] += 1
        # kromosom
        if qc.replace("chr", "") == pc.replace("chr", ""):
            S["same_chromosome"] += 1
            shifts[pc].append(qp - pp)
        else:
            S["moved_to_other_chromosome"] += 1
            perchr[pc]["moved_chr"] += 1
            if not qc.replace("chr", "").isdigit() or not (1 <= int(qc.replace("chr", "")) <= 29):
                S["moved_to_nonautosome_or_unplaced"] += 1
            P("moved_chromosome", pre, post)
        # duplikat posisi di file post
        pk = (qc, qp)
        if pk == prev_post:
            S["duplicate_post_position"] += 1
            P("duplicate_post_position", pre, post)
        prev_post = pk
        # urutan (inversi lokal): rank pre harus naik sepanjang posisi post di kromosom yg sama
        lk = (qc, pc)
        if lk in last and int(prk) < last[lk]:
            S["order_inversions"] += 1
        last[lk] = int(prk)
        # alel
        if qr == pr and qa == pa:
            S["alleles_identical"] += 1
            if qg == pg:
                S["genotypes_identical"] += 1
            else:
                S["genotypes_changed_DISCORDANT"] += 1; P("genotype_changed", pre, post)
            if qac != pac:
                S["AC_changed_DISCORDANT"] += 1
        elif qr == pa and qa == pr:
            S["alleles_swapped_REF_ALT"] += 1
            if qg == flipgt(pg):
                S["swapped_genotypes_correctly_recoded"] += 1
            else:
                S["swapped_genotypes_NOT_recoded_DISCORDANT"] += 1; P("swapped_gt_not_recoded", pre, post)
            if qac != pan - pac:
                S["swapped_AC_not_inverted"] += 1
        elif qr == pr.translate(COMP) and qa == pa.translate(COMP):
            S["alleles_strand_flipped(complement)"] += 1
            P("strand_flip", pre, post)
        else:
            S["alleles_changed_other"] += 1
            P("alleles_changed", pre, post)
        if vtype(pr, pa) == "SNP" and ambiguous(pr, pa):
            S["ambiguous_AT_CG_SNPs_lifted"] += 1
    prob.close()

    if a.preonly and os.path.exists(a.preonly):
        for line in open(a.preonly):
            S["not_in_lifted_file"] += 1
            perchr[line.split("\t")[1]]["missing"] += 1
    rej = collections.Counter()
    if a.rejected and os.path.exists(a.rejected):
        for line in open(a.rejected):
            f = line.rstrip("\n").split("\t")
            rej[f[8]] += 1

    # tulis ringkasan
    pre = S["pre_total"] or 1
    rows = [
        ("pre_total_variants_ARS-UCD1.2", S["pre_total"], ""),
        ("pre_biallelic_SNPs", S["pre_SNP"], ""),
        ("pre_multiallelic", S["pre_multiallelic"], ""),
        ("pre_indels", S["pre_indel"], ""),
        ("lifted_to_ARS-UCD2.0", S["lifted"], f"{S['lifted']/pre*100:.2f}% of pre"),
        ("not_in_lifted_file", S["not_in_lifted_file"], f"{S['not_in_lifted_file']/pre*100:.2f}% of pre"),
        ("same_chromosome", S["same_chromosome"], ""),
        ("moved_to_other_chromosome", S["moved_to_other_chromosome"], ""),
        ("moved_to_nonautosome_or_unplaced", S["moved_to_nonautosome_or_unplaced"], ""),
        ("order_inversions_(local_rearrangements)", S["order_inversions"], ""),
        ("duplicate_positions_after_liftover", S["duplicate_post_position"], ""),
        ("alleles_identical", S["alleles_identical"], ""),
        ("  genotypes_identical", S["genotypes_identical"], ""),
        ("  genotypes_changed_DISCORDANT", S["genotypes_changed_DISCORDANT"], "should be 0"),
        ("  AC_changed_DISCORDANT", S["AC_changed_DISCORDANT"], "should be 0"),
        ("alleles_swapped_REF_ALT", S["alleles_swapped_REF_ALT"], "REF in ARS-UCD2.0 = old ALT"),
        ("  swapped_genotypes_correctly_recoded", S["swapped_genotypes_correctly_recoded"], ""),
        ("  swapped_genotypes_NOT_recoded_DISCORDANT", S["swapped_genotypes_NOT_recoded_DISCORDANT"], "should be 0"),
        ("  swapped_AC_not_inverted", S["swapped_AC_not_inverted"], "should be 0"),
        ("alleles_strand_flipped(complement)", S["alleles_strand_flipped(complement)"], "region inverted between assemblies"),
        ("alleles_changed_other", S["alleles_changed_other"], ""),
        ("ambiguous_AT_CG_SNPs_lifted", S["ambiguous_AT_CG_SNPs_lifted"], "strand cannot be verified from alleles"),
    ]
    for r, n in rej.most_common():
        rows.append((f"rejected_{r}", n, f"{n/pre*100:.2f}% of pre"))
    allshift = [s for v in shifts.values() for s in v]
    if allshift:
        absd = [abs(x) for x in allshift]
        rows += [("position_shift_median_bp", int(statistics.median(allshift)), "post - pre, same chromosome"),
                 ("position_shift_abs_median_bp", int(statistics.median(absd)), ""),
                 ("pct_shift_|<=1kb|", round(sum(x <= 1000 for x in absd) / len(absd) * 100, 2), ""),
                 ("pct_shift_|<=100kb|", round(sum(x <= 100000 for x in absd) / len(absd) * 100, 2), ""),
                 ("pct_shift_|>1Mb|", round(sum(x > 1_000_000 for x in absd) / len(absd) * 100, 2), "")]
    with open(a.out + "_summary.tsv", "w") as o:
        o.write("metric\tvalue\tnote\n")
        for r in rows:
            o.write(f"{r[0]}\t{r[1]}\t{r[2]}\n")

    with open(a.out + "_per_chrom.tsv", "w") as o:
        o.write("chr\tpre\tlifted\tpct_lifted\tnot_lifted\tmoved_to_other_chr\tshift_median_bp\tshift_abs_max_bp\n")
        for c in sorted(perchr, key=lambda x: (not x.replace("chr", "").isdigit(), int(x.replace("chr", "")) if x.replace("chr", "").isdigit() else 0, x)):
            v = perchr[c]; sh = shifts.get(c, [])
            o.write(f"{c}\t{v['pre']}\t{v['lifted']}\t{(v['lifted']/v['pre']*100 if v['pre'] else 0):.2f}\t{v['pre']-v['lifted']}\t"
                    f"{v['moved_chr']}\t{int(statistics.median(sh)) if sh else 'NA'}\t{max(abs(x) for x in sh) if sh else 'NA'}\n")
    with open(a.out + "_by_maf.tsv", "w") as o:
        o.write("MAF_class_in_15_indicine\tpre\tlifted\tpct_lifted\n")
        for c in ["monomorphic", "MAF<0.05", "0.05-0.1", "0.1-0.2", "0.2-0.5", "multiallelic/NA"]:
            v = bymaf[c]
            if v["pre"]:
                o.write(f"{c}\t{v['pre']}\t{v['lifted']}\t{v['lifted']/v['pre']*100:.2f}\n")
    with open(a.out + "_shift.tsv", "w") as o:
        o.write("chr\tshift_bin\tn\n")
        bins = [(-10**12, -10**6), (-10**6, -10**5), (-10**5, -10**3), (-10**3, 0), (0, 1), (1, 10**3 + 1),
                (10**3 + 1, 10**5 + 1), (10**5 + 1, 10**6 + 1), (10**6 + 1, 10**12)]
        lab = ["<-1Mb", "-1Mb..-100kb", "-100kb..-1kb", "-1kb..-1", "0", "1..1kb", "1kb..100kb", "100kb..1Mb", ">1Mb"]
        for c, v in shifts.items():
            cnt = collections.Counter()
            for x in v:
                for (lo, hi), l in zip(bins, lab):
                    if lo <= x < hi:
                        cnt[l] += 1; break
            for l in lab:
                o.write(f"{c}\t{l}\t{cnt[l]}\n")
    for r in rows:
        print(f"{r[0]:<48}{r[1]:>14}  {r[2]}")


# ----------------------------------------------------------------------------- refcheck
class Fasta:
    def __init__(self, fa):
        self.f = open(fa, "rb"); self.idx = {}
        for l in open(fa + ".fai"):
            n, ln, off, lb, lw = l.split("\t")[:5]
            self.idx[n] = (int(ln), int(off), int(lb), int(lw))

    def base(self, c, pos, n=1):
        if c not in self.idx:
            c2 = c[3:] if c.startswith("chr") else "chr" + c
            if c2 not in self.idx:
                return None
            c = c2
        ln, off, lb, lw = self.idx[c]
        if pos < 1 or pos + n - 1 > ln:
            return None
        s = []
        for p in range(pos - 1, pos - 1 + n):
            self.f.seek(off + (p // lb) * lw + p % lb); s.append(self.f.read(1).decode())
        return "".join(s).upper()


def cmd_refcheck(a):
    fa = Fasta(a.fasta); c = collections.Counter()
    for line in open(a.tsv):
        f = line.split("\t"); chrom, pos, ref, alt = f[1], int(f[2]), f[3], f[4]
        b = fa.base(chrom, pos, len(ref))
        if b is None:
            c["contig_or_pos_not_in_fasta"] += 1
        elif b == ref:
            c["REF_matches"] += 1
        elif b == alt and len(ref) == len(alt) == 1:
            c["fasta_base_equals_ALT(swap_needed)"] += 1
        elif "N" in b:
            c["fasta_N"] += 1
        else:
            c["REF_mismatch"] += 1
    tot = sum(c.values()) or 1
    with open(a.out, "w") as o:
        o.write("metric\tn\tpct\n")
        for k, v in c.most_common():
            o.write(f"{k}\t{v}\t{v/tot*100:.3f}\n")
    print(open(a.out).read())


# ----------------------------------------------------------------------------- overlap
def cmd_overlap(a):
    """bandingkan file post (TSV hasil extract, diurutkan chr/pos) dengan VCF lain (posisi + alel)"""
    other = {}
    for line in opn(a.vcf):
        if line[0] == "#":
            continue
        p = line.split("\t", 6)
        other[(p[0].replace("chr", ""), int(p[1]))] = (p[3], p[4])
    c = collections.Counter(); c["other_sites"] = len(other)
    for line in open(a.tsv):
        f = line.split("\t"); k = (f[1].replace("chr", ""), int(f[2])); ref, alt = f[3], f[4]
        c["lifted_sites"] += 1
        if k not in other:
            continue
        c["shared_position"] += 1
        r2, a2 = other[k]
        if ref == r2 and alt == a2:
            c["  same_REF_ALT"] += 1
        elif ref == r2:
            c["  same_REF_different_ALT"] += 1
        elif ref == a2 and alt == r2:
            c["  REF_ALT_swapped"] += 1
        elif ref == r2.translate(COMP) and alt == a2.translate(COMP):
            c["  strand_complement"] += 1
        else:
            c["  REF_differs(mismatch)"] += 1
    with open(a.out, "w") as o:
        o.write("metric\tn\n")
        for k in ["other_sites", "lifted_sites", "shared_position", "  same_REF_ALT", "  same_REF_different_ALT",
                  "  REF_ALT_swapped", "  strand_complement", "  REF_differs(mismatch)"]:
            o.write(f"{k}\t{c[k]}\n")
    print(open(a.out).read())


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); sp = ap.add_subparsers(dest="cmd", required=True)
    e = sp.add_parser("extract"); e.add_argument("vcf"); e.add_argument("out"); e.add_argument("--key", default="id", choices=["id", "original"])
    s = sp.add_parser("summary"); s.add_argument("--pre", required=True); s.add_argument("--joined", required=True)
    s.add_argument("--preonly"); s.add_argument("--rejected"); s.add_argument("--out", required=True); s.add_argument("--max-problem", type=int, default=2000)
    r = sp.add_parser("refcheck"); r.add_argument("tsv"); r.add_argument("fasta"); r.add_argument("out")
    o = sp.add_parser("overlap"); o.add_argument("tsv"); o.add_argument("vcf"); o.add_argument("out")
    a = ap.parse_args()
    {"extract": cmd_extract, "summary": cmd_summary, "refcheck": cmd_refcheck, "overlap": cmd_overlap}[a.cmd](a)
