
import csv

import html

import sys

from collections import defaultdict



coord_file = sys.argv[1]

genomic_fasta = sys.argv[2]

out_html = sys.argv[3]



def read_fasta(path):

    seqs = {}

    current = None

    parts = []

    headers = {}



    with open(path) as f:

        for line in f:

            line = line.strip()

            if not line:

                continue

            if line.startswith(">"):

                if current:

                    seqs[current] = "".join(parts).upper()

                header = line[1:]

                gene_id = header.split("|")[0]

                current = gene_id

                headers[gene_id] = header

                parts = []

            else:

                parts.append(line)



    if current:

        seqs[current] = "".join(parts).upper()



    return seqs, headers



seqs, headers = read_fasta(genomic_fasta)



features = defaultdict(list)

genes = {}



with open(coord_file) as f:

    reader = csv.DictReader(f, delimiter="\t")

    for row in reader:

        gene = row["gene_id"]

        feature = row["feature"]

        start = int(row["start"])

        end = int(row["end"])

        strand = row["strand"]



        if feature == "gene":

            genes[gene] = {

                "chrom": row["chrom"],

                "start": start,

                "end": end,

                "strand": strand

            }

        elif feature in ["exon", "intron", "CDS_part"]:

            features[gene].append({

                "feature": feature,

                "number": row["feature_number"],

                "chrom": row["chrom"],

                "start": start,

                "end": end,

                "strand": strand

            })



def rel_interval(gene_info, start, end):

    gene_start = gene_info["start"]

    gene_end = gene_info["end"]

    strand = gene_info["strand"]



    if strand == "+":

        rel_start = start - gene_start

        rel_end = end - gene_start + 1

    else:

        rel_start = gene_end - end

        rel_end = gene_end - start + 1



    return rel_start, rel_end



styles = """

<style>

body {

    font-family: Arial, sans-serif;

    margin: 30px;

}

.sequence {

    font-family: Consolas, Courier New, monospace;

    font-size: 11px;

    line-height: 1.5;

    white-space: pre-wrap;

    word-break: break-all;

}

.cds {

    background-color: #9AE6B4;

}

.exon {

    background-color: #90CDF4;

}

.intron {

    background-color: #E2E8F0;

}

.legend span {

    padding: 3px 10px;

    margin-right: 10px;

    border: 1px solid #999;

}

table {

    border-collapse: collapse;

    margin-bottom: 20px;

}

td, th {

    border: 1px solid #999;

    padding: 5px 8px;

}

</style>

"""



with open(out_html, "w") as out:

    out.write("<html><head><meta charset='UTF-8'>")

    out.write(styles)

    out.write("</head><body>")



    out.write("<h1>Colored Chinese Spring Gene Sequences</h1>")

    out.write("<p><b>Color key:</b></p>")

    out.write("<p class='legend'>")

    out.write("<span class='cds'>CDS</span>")

    out.write("<span class='exon'>Exon / UTR</span>")

    out.write("<span class='intron'>Intron</span>")

    out.write("</p>")



    for gene, seq in seqs.items():

        if gene not in genes:

            continue



        gene_info = genes[gene]

        labels = ["intron"] * len(seq)



        # First mark exons blue

        for feat in features[gene]:

            if feat["feature"] == "exon":

                rs, re = rel_interval(gene_info, feat["start"], feat["end"])

                for i in range(max(0, rs), min(len(seq), re)):

                    labels[i] = "exon"



        # Then overwrite CDS regions green

        for feat in features[gene]:

            if feat["feature"] == "CDS_part":

                rs, re = rel_interval(gene_info, feat["start"], feat["end"])

                for i in range(max(0, rs), min(len(seq), re)):

                    labels[i] = "cds"



        out.write(f"<h2>{html.escape(gene)}</h2>")

        out.write("<table>")

        out.write("<tr><th>Chromosome</th><th>Start</th><th>End</th><th>Strand</th><th>Length</th></tr>")

        out.write(

            f"<tr><td>{gene_info['chrom']}</td>"

            f"<td>{gene_info['start']}</td>"

            f"<td>{gene_info['end']}</td>"

            f"<td>{gene_info['strand']}</td>"

            f"<td>{len(seq)} bp</td></tr>"

        )

        out.write("</table>")



        out.write("<div class='sequence'>")



        current_class = labels[0]

        buffer = []



        for base, cls in zip(seq, labels):

            if cls != current_class:

                out.write(f"<span class='{current_class}'>" + html.escape("".join(buffer)) + "</span>")

                buffer = []

                current_class = cls

            buffer.append(base)



        if buffer:

            out.write(f"<span class='{current_class}'>" + html.escape("".join(buffer)) + "</span>")



        out.write("</div><hr>")



    out.write("</body></html>")



print(f"Created: {out_html}")

