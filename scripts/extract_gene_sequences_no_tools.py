
import sys

from collections import defaultdict



gff_file = sys.argv[1]

fasta_file = sys.argv[2]

out_prefix = sys.argv[3]



def parse_attrs(attr_text):

    attrs = {}

    for item in attr_text.strip().split(";"):

        if "=" in item:

            k, v = item.split("=", 1)

            attrs[k] = v

    return attrs



def clean_id(x):

    return x.replace("gene:", "").replace("transcript:", "").replace("mRNA:", "").replace("CDS:", "")



def revcomp(seq):

    table = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")

    return seq.translate(table)[::-1].upper()



def write_fasta(handle, name, seq, width=80):

    handle.write(f">{name}\n")

    for i in range(0, len(seq), width):

        handle.write(seq[i:i+width] + "\n")



# -----------------------------

# Parse GFF3

# -----------------------------

genes = {}

transcripts = {}

features_by_tx = defaultdict(lambda: {"exon": [], "CDS": []})



with open(gff_file) as f:

    for line in f:

        if line.startswith("#") or not line.strip():

            continue



        parts = line.rstrip("\n").split("\t")

        if len(parts) < 9:

            continue



        chrom, source, feature, start, end, score, strand, phase, attrs_text = parts

        start, end = int(start), int(end)

        attrs = parse_attrs(attrs_text)



        if feature == "gene":

            gene_id = clean_id(attrs.get("gene_id", attrs.get("ID", "")))

            genes[gene_id] = {

                "chrom": chrom,

                "start": start,

                "end": end,

                "strand": strand

            }



        elif feature in ("mRNA", "transcript"):

            tx_id = clean_id(attrs.get("transcript_id", attrs.get("ID", "")))

            parent_gene = clean_id(attrs.get("Parent", ""))

            transcripts[tx_id] = {

                "gene": parent_gene,

                "chrom": chrom,

                "start": start,

                "end": end,

                "strand": strand

            }



        elif feature in ("exon", "CDS"):

            parent_tx = clean_id(attrs.get("Parent", ""))

            features_by_tx[parent_tx][feature].append({

                "chrom": chrom,

                "start": start,

                "end": end,

                "strand": strand,

                "phase": phase

            })



needed_chroms = set()

for g in genes.values():

    needed_chroms.add(g["chrom"])

for tx in transcripts.values():

    needed_chroms.add(tx["chrom"])



# -----------------------------

# Build simple FASTA index

# -----------------------------

index = {}



with open(fasta_file, "rb") as f:

    current = None

    seq_len = 0

    seq_offset = None

    line_bases = None

    line_bytes = None



    while True:

        pos = f.tell()

        line = f.readline()

        if not line:

            if current is not None:

                index[current] = {

                    "length": seq_len,

                    "offset": seq_offset,

                    "line_bases": line_bases,

                    "line_bytes": line_bytes

                }

            break



        if line.startswith(b">"):

            if current is not None:

                index[current] = {

                    "length": seq_len,

                    "offset": seq_offset,

                    "line_bases": line_bases,

                    "line_bytes": line_bytes

                }



            current = line[1:].decode().strip().split()[0]

            seq_len = 0

            seq_offset = f.tell()

            line_bases = None

            line_bytes = None



        else:

            stripped = line.rstrip(b"\r\n")

            if line_bases is None:

                line_bases = len(stripped)

                line_bytes = len(line)

            seq_len += len(stripped)



def fetch_seq(chrom, start, end, strand="+"):

    """

    Fetch 1-based inclusive FASTA interval.

    Reverse-complement if strand is '-'.

    """

    if chrom not in index:

        raise ValueError(f"Chromosome {chrom} not found in FASTA index")



    info = index[chrom]

    offset = info["offset"]

    line_bases = info["line_bases"]

    line_bytes = info["line_bytes"]



    seq_parts = []

    remaining = end - start + 1

    cur = start - 1



    with open(fasta_file, "rb") as f:

        while remaining > 0:

            line_idx = cur // line_bases

            line_pos = cur % line_bases

            take = min(line_bases - line_pos, remaining)



            file_pos = offset + line_idx * line_bytes + line_pos

            f.seek(file_pos)

            seq_parts.append(f.read(take).decode())



            cur += take

            remaining -= take



    seq = "".join(seq_parts).upper()



    if strand == "-":

        seq = revcomp(seq)



    return seq



# -----------------------------

# Write output files

# -----------------------------

genomic_out = open(out_prefix + "_genomic.fa", "w")

exon_out = open(out_prefix + "_exons.fa", "w")

intron_out = open(out_prefix + "_introns.fa", "w")

cds_out = open(out_prefix + "_CDS.fa", "w")

cdna_out = open(out_prefix + "_cDNA.fa", "w")

coord_out = open(out_prefix + "_coordinates.tsv", "w")



coord_out.write("gene_id\ttranscript_id\tfeature\tfeature_number\tchrom\tstart\tend\tstrand\tlength\n")



# Genomic sequence per gene

for gene_id, g in sorted(genes.items()):

    seq = fetch_seq(g["chrom"], g["start"], g["end"], g["strand"])

    write_fasta(

        genomic_out,

        f"{gene_id}|genomic|{g['chrom']}:{g['start']}-{g['end']}({g['strand']})",

        seq

    )

    coord_out.write(f"{gene_id}\t.\tgene\t.\t{g['chrom']}\t{g['start']}\t{g['end']}\t{g['strand']}\t{g['end']-g['start']+1}\n")



# Exons, introns, CDS, cDNA per transcript

for tx_id, tx in sorted(transcripts.items()):

    gene_id = tx["gene"]

    strand = tx["strand"]



    exons = features_by_tx[tx_id]["exon"]

    cds_list = features_by_tx[tx_id]["CDS"]



    # transcript-order sorting

    exons_tx_order = sorted(exons, key=lambda x: x["start"], reverse=(strand == "-"))

    cds_tx_order = sorted(cds_list, key=lambda x: x["start"], reverse=(strand == "-"))



    cdna_seq_parts = []

    cds_seq_parts = []



    # Exons

    for i, e in enumerate(exons_tx_order, start=1):

        seq = fetch_seq(e["chrom"], e["start"], e["end"], strand)

        cdna_seq_parts.append(seq)

        name = f"{tx_id}|{gene_id}|exon{i}|{e['chrom']}:{e['start']}-{e['end']}({strand})"

        write_fasta(exon_out, name, seq)

        coord_out.write(f"{gene_id}\t{tx_id}\texon\t{i}\t{e['chrom']}\t{e['start']}\t{e['end']}\t{strand}\t{e['end']-e['start']+1}\n")



    # Introns are gaps between exons in genomic order, then numbered in transcript direction

    exons_genomic = sorted(exons, key=lambda x: x["start"])

    introns = []



    for i in range(len(exons_genomic) - 1):

        left = exons_genomic[i]

        right = exons_genomic[i + 1]

        intron_start = left["end"] + 1

        intron_end = right["start"] - 1



        if intron_start <= intron_end:

            introns.append({

                "chrom": left["chrom"],

                "start": intron_start,

                "end": intron_end,

                "strand": strand

            })



    if strand == "-":

        introns = list(reversed(introns))



    for i, intron in enumerate(introns, start=1):

        seq = fetch_seq(intron["chrom"], intron["start"], intron["end"], strand)

        name = f"{tx_id}|{gene_id}|intron{i}|{intron['chrom']}:{intron['start']}-{intron['end']}({strand})"

        write_fasta(intron_out, name, seq)

        coord_out.write(f"{gene_id}\t{tx_id}\tintron\t{i}\t{intron['chrom']}\t{intron['start']}\t{intron['end']}\t{strand}\t{intron['end']-intron['start']+1}\n")



    # CDS

    for i, c in enumerate(cds_tx_order, start=1):

        seq = fetch_seq(c["chrom"], c["start"], c["end"], strand)

        cds_seq_parts.append(seq)

        name = f"{tx_id}|{gene_id}|CDS_part{i}|{c['chrom']}:{c['start']}-{c['end']}({strand})"

        coord_out.write(f"{gene_id}\t{tx_id}\tCDS_part\t{i}\t{c['chrom']}\t{c['start']}\t{c['end']}\t{strand}\t{c['end']-c['start']+1}\n")



    if cdna_seq_parts:

        write_fasta(cdna_out, f"{tx_id}|{gene_id}|cDNA", "".join(cdna_seq_parts))



    if cds_seq_parts:

        write_fasta(cds_out, f"{tx_id}|{gene_id}|CDS", "".join(cds_seq_parts))



genomic_out.close()

exon_out.close()

intron_out.close()

cds_out.close()

cdna_out.close()

coord_out.close()



print("Done.")

print("Created:")

print(out_prefix + "_genomic.fa")

print(out_prefix + "_exons.fa")

print(out_prefix + "_introns.fa")

print(out_prefix + "_CDS.fa")

print(out_prefix + "_cDNA.fa")

print(out_prefix + "_coordinates.tsv")

