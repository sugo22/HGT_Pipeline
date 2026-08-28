"""
Author: Suhotro Gorai
Date: 2026-10-20
Script Name: blast_fs_rs_comb.py (adapted and modified from https://github.com/genomesolver/CSPpipeline/blob/master/blast_research.py)
Script Description:
This script performs a BLAST search for a given accession number, retrieves the top hit, and then performs a reverse BLAST on that top hit to check for horizontal gene transfer events.
The results are saved in both XML and CSV formats.
"""

## importing necessary libraries from BioPython
from Bio.Blast import NCBIWWW
from Bio.Blast import NCBIXML
##importing library to write the results in csv format
import csv

## functions for the script
#### function to run BLASTP search against the nr database with accession as input and optional entrez query parameter
def blast_search(accession, entrez_query=None):
    """Run BLASTP search with optional Entrez query."""
    return NCBIWWW.qblast(
        program="blastp",
        database="nr",
        sequence=accession,
        entrez_query=entrez_query)

def get_full_accession(hit):
    """Extract the full accession"""
    parts = hit.hit_id.split("|")
    for p in parts:
        if "." in p:
            return p
    return hit.accession

def process_results(accession, xml_file, csv_file):
    """Parse XML, print top hit, and store results in CSV."""
    with open(xml_file) as result_handle:
        blast_record = NCBIXML.read(result_handle)

    if not blast_record.alignments:
        print("No hits found.")
        return None

    top_hit = blast_record.alignments[0]
    full_acc = get_full_accession(top_hit)

    print(f"Top hit accession: {full_acc}")

    # If top hit is the same as query, move to next hit
    if full_acc == accession and len(blast_record.alignments) > 1:
        print("The top hit is the same as the query sequence.")
        top_hit = blast_record.alignments[1]
        full_acc = get_full_accession(top_hit)

    evalue = top_hit.hsps[0].expect
    description = top_hit.hit_def

    print("Accession:", full_acc)
    print("E-value:", evalue)
    print("Description:", description)

    with open(csv_file, "w", newline="") as csv_out:
        writer = csv.writer(csv_out)
        writer.writerow(["Query", "TopHitAccession", "Evalue", "Description"])
        writer.writerow([accession, full_acc, evalue, description])

    return full_acc   # return top hit accession

def run_blast(accession, reverse=False):
    """Run either normal BLAST or reverse BLAST."""
    if reverse:
        print(f"Performing reverse BLAST search for accession: {accession}")
        result_stream = blast_search(accession, entrez_query="Viruses[Organism]")
        output_file = f"{accession}_reverse_blast_results.xml"
        csv_file = f"{accession}_reverse_blast_results.csv"
    else:
        print(f"Performing BLAST search for accession: {accession}")
        result_stream = blast_search(accession)
        output_file = f"{accession}_blast_results.xml"
        csv_file = f"{accession}_blast_results.csv"

    print("BLAST search completed.")

    # Save the output into an XML format
    with open(output_file, "w") as out_blast:
        out_blast.write(result_stream.read())

    # Parse the result, print and write the CSV file
    return process_results(accession, output_file, csv_file)

## main portion of the pipeline
if __name__ == "__main__":
    accession = input("Enter accession number: ")  # user-provided accession

    # Run normal BLAST
    top_hit = run_blast(accession, reverse=False)

    # Automatically run reverse BLAST using top hit
    if top_hit:
        print(f"\nAutomatically running reverse BLAST on top hit: {top_hit}")
        reverse_top_hit = run_blast(top_hit, reverse=True)   # <-- capture reverse BLAST top hit
    else:
        print("No top hit found; reverse BLAST skipped.")
        reverse_top_hit = None

    # Compare reverse BLAST top hit to original accession
    if reverse_top_hit == accession:
        print("Yes, this is a horizontal gene transfer event.")
    else:
        print("No, this is not a horizontal gene transfer event.")