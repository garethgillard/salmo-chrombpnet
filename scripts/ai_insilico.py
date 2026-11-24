"""In-silico allele mapping check for allelic imbalance (step 4; G, 2026-11-24: "make reads carrying each allele, map
them with the same bwa as nf-core, and keep only sites where both alleles map back equally").

For every het site, reads of the libraries' length are cut from the reference around it, one for each offset of the
SNP in the read (read length reads per allele, the SNP at position 0, 1, ..., length - 1 of the read), once with the
reference allele and once with the alternative allele. They are mapped with bwa mem -M (nf-core/atacseq 1.2.1's
aligner and settings), single-end. A read maps back when its primary alignment is on the site's chromosome, starts
where it was cut, and has mapping quality >= the counting's minimum. A site is kept when as many reference-allele
reads as alternative-allele reads map back: then neither allele's reads are lost more often, so the counts at the site
are not biased toward the reference by mapping. Reads that would run off the chromosome are not made, for either allele.

  python ai_insilico.py reads <sites tsv: chrom pos ref alt> <windows fasta> <read length>  > reads.fq
      windows fasta: `samtools faidx <genome> <chrom>:<pos - L + 1>-<pos + L - 1>` for every site (any order)
  python ai_insilico.py check <read length> <min mapq> < bwa SAM  > per-site table
      columns: chrom, pos, ref_reads_made, alt_reads_made, ref_mapped_back, alt_mapped_back, keep (1/0)
"""
import sys


def windows(path):
    name, seq = None, []
    for line in open(path):
        line = line.rstrip("\n")
        if line.startswith(">"):
            if name:
                yield name, "".join(seq)
            name, seq = line[1:].split()[0], []
        else:
            seq.append(line)
    if name:
        yield name, "".join(seq)


def make_reads(sites_path, fasta_path, length):
    sites = {}
    for line in open(sites_path):
        chrom, pos, ref, alt = line.rstrip("\n").split("\t")[:4]
        if chrom == "chrom":
            continue
        sites[(chrom, int(pos))] = (ref.upper(), alt.upper())
    out = sys.stdout
    qual = "I" * length
    for name, seq in windows(fasta_path):
        chrom, rng = name.rsplit(":", 1)
        start, end = (int(x) for x in rng.split("-"))
        pos = start + length - 1                      # the window was centred on the site
        if (chrom, pos) not in sites:                 # a window clipped at the chromosome start: find its site
            pos = end - length + 1
            if (chrom, pos) not in sites:
                continue
        ref, alt = sites[(chrom, pos)]
        seq = seq.upper()
        centre = pos - start                          # index of the site in the window
        if seq[centre] != ref:
            sys.stderr.write(f"reference base differs at {chrom}:{pos} ({seq[centre]} vs {ref}); site skipped\n")
            continue
        for k in range(length):                       # the SNP at index k of the read
            s = centre - k                            # read start in the window
            if s < 0 or s + length > len(seq):
                continue                              # runs off the chromosome: made for neither allele
            read = seq[s:s + length]
            for allele, base in (("ref", ref), ("alt", alt)):
                r = read[:k] + base + read[k + 1:]
                out.write(f"@{chrom}:{pos}:{allele}:{start + s}\n{r}\n+\n{qual}\n")


def check(length, min_mapq):
    made, back = {}, {}
    for line in sys.stdin:
        if line.startswith("@"):
            continue
        f = line.split("\t", 6)
        flag = int(f[1])
        if flag & 0x900:                              # secondary or supplementary
            continue
        chrom, pos, allele, start = f[0].rsplit(":", 3)
        key = (chrom, int(pos))
        made.setdefault(key, {"ref": 0, "alt": 0})[allele] += 1
        back.setdefault(key, {"ref": 0, "alt": 0})
        if not flag & 0x4 and f[2] == chrom and int(f[3]) == int(start) and int(f[4]) >= min_mapq:
            back[key][allele] += 1
    out = sys.stdout
    out.write("chrom\tpos\tref_reads_made\talt_reads_made\tref_mapped_back\talt_mapped_back\tkeep\n")
    for key in sorted(made, key=lambda k: (int(k[0]) if k[0].isdigit() else 999, k[0], k[1])):
        m, b = made[key], back[key]
        keep = int(m["ref"] == m["alt"] and b["ref"] == b["alt"])
        out.write(f"{key[0]}\t{key[1]}\t{m['ref']}\t{m['alt']}\t{b['ref']}\t{b['alt']}\t{keep}\n")


if __name__ == "__main__":
    if sys.argv[1] == "reads":
        make_reads(sys.argv[2], sys.argv[3], int(sys.argv[4]))
    elif sys.argv[1] == "check":
        check(int(sys.argv[2]), int(sys.argv[3]))
    else:
        raise SystemExit(__doc__)
