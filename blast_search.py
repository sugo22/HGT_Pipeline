"""
Author: Suhotro Gorai
Date: 2026-10-20
Script Name: blast_search.py
Script Description: Perform BLAST search for a given accession number.
"""
## importing necessary libraries from BioPython
from Bio.Blast import NCBIWWW
from Bio.Blast import NCBIXML

def blast_search(sequence):
    return NCBIWWW.qblast(program="blastp", database="nr", sequence=sequence)

def get_full_accession(hit):
    parts = hit.hit_id.split("|")
    for p in parts:
        if "." in p:  # versioned accession
            return p
    return hit.accession

accession = input("Enter accession number: ")
print(f"Performing BLAST search for accession: {accession}")
result_qb = blast_search(accession)
print("BLAST search completed.")

output_file = f"{accession}_blast_results.xml"
with open(output_file, "w") as out_blast:
    out_blast.write(result_qb.read())

with open(output_file) as result_handle:
    blast_record = NCBIXML.read(result_handle)

print("Total number of hits:", len(blast_record.alignments))

if blast_record.alignments:
    top_hit = blast_record.alignments[0]
    full_acc = get_full_accession(top_hit)
    print(f"Top hit accession: {full_acc}")

    if full_acc == accession:
        print("The top hit is the same as the query sequence.")
        top_hit = blast_record.alignments[1]
        full_acc = get_full_accession(top_hit)
        print("Accession:", full_acc)
        print("E-value:", top_hit.hsps[0].expect)
        print("Description:", top_hit.hit_def)
    else:
        print("Accession:", full_acc)
        print("E-value:", top_hit.hsps[0].expect)
        print("Description:", top_hit.hit_def)
else:
    print("No hits found.")