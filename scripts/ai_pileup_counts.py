"""Allele counts at heterozygous sites from `samtools mpileup` output (step 4, allelic imbalance).

stdin: samtools mpileup lines (chrom, pos, reference base, depth, bases, qualities) at one fish's het sites, with -f
so that '.' and ',' are reference matches. argv[1]: that fish's het sites (chrom, pos, ref, alt, dr2, gp_het; no
header). stdout: chrom, pos, ref, alt, dr2, gp_het, ref_reads, alt_reads, other_reads, ref_base_ok (the FASTA's base at
pos equals the VCF's ref: 1, else 0; NA where no read covers the site). Sites without any read have zero counts.

Bases are read as samtools writes them: '^' plus the next character starts a read, '$' ends one, '+n'/'-n' plus n
characters is an indel after the base, '*' and '#' a deletion, '>'/'<' a reference skip; '.'/',' = reference base.
"""
import sys

sites = {}
order = []
for line in open(sys.argv[1]):
    chrom, pos, ref, alt, dr2, gp = line.rstrip("\n").split("\t")[:6]
    sites[(chrom, int(pos))] = [ref.upper(), alt.upper(), dr2, gp, 0, 0, 0, "NA"]
    order.append((chrom, int(pos)))

for line in sys.stdin:
    f = line.rstrip("\n").split("\t")
    key = (f[0], int(f[1]))
    if key not in sites:
        continue
    s = sites[key]
    refbase = f[2].upper()
    s[7] = int(refbase == s[0])
    bases = f[4] if len(f) > 4 else ""
    i, n = 0, len(bases)
    counts = {}
    while i < n:
        c = bases[i]
        if c == "^":
            i += 2
            continue
        if c == "$":
            i += 1
            continue
        if c in "+-":
            j = i + 1
            while j < n and bases[j].isdigit():
                j += 1
            i = j + int(bases[i + 1:j])
            continue
        b = refbase if c in ".," else c.upper()
        if b in "ACGT":
            counts[b] = counts.get(b, 0) + 1
        i += 1
    s[4] = counts.get(s[0], 0)
    s[5] = counts.get(s[1], 0)
    s[6] = sum(v for k, v in counts.items() if k not in (s[0], s[1]))

out = sys.stdout
for key in order:
    ref, alt, dr2, gp, r, a, o, ok = sites[key]
    out.write(f"{key[0]}\t{key[1]}\t{ref}\t{alt}\t{dr2}\t{gp}\t{r}\t{a}\t{o}\t{ok}\n")
