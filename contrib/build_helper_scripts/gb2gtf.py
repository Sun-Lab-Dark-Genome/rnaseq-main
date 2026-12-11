#!/usr/bin/python3

import sys
import os
import re
import argparse
from Bio import SeqIO


version_regex = re.compile("\.\d*$")  # for removing version from accno
def remove_version(rec_id):
    """
    Remove version from accession number
    """
    return version_regex.sub("", rec_id)


class Logger:
    """
    Class for logging to a file or stdout
    """
    def __init__(self, fname):
        """
        Constructor opens the log handle if fname is not empty
        """
        self.log_handle = sys.stdout
        if fname:
            self.log_handle = open(fname, "a")
    
    def log(self, *args, **kwargs):
        """
        Convert args to strings and write to the log file
        """
        newline = kwargs.get('newline', True)
        log_string = "".join(str(arg) for arg in args) + ('\n' if newline
            else '')
        self.log_handle.write(log_string)



# command line arguments
parser = argparse.ArgumentParser(description="Extract sequences and" 
    + " gene info from genbank (gbff) file")
parser.add_argument("input_file")
parser.add_argument("-p", "--prefix", help="prefix for gene names")
parser.add_argument("-l", "--logfile")

args = parser.parse_args()

# output file names and handles
basename, ext = os.path.splitext(args.input_file)
gtf_handle = open("genes.gtf", "w")
logger = Logger(args.logfile)
fna_handle = open(basename + ".fna", "w")

# convert to taxinfo + fasta
gb_handle = open(args.input_file, 'r')
gb_rec_iter = SeqIO.parse(gb_handle, "genbank")  # iterator
gb_rec = None  # need to define it in order to handle the possible error
                # in the beginning of file
# Here we use a 'while' loop and manually call iterator's next() method.
# This provides a possibility of protecting only the next() call 
# (i. e., only reading the record, not postprocessing it) with the 
# try ... except guards; this is the advantage over using a 'for' loop.
while True:
    try:
        # we try to handle the errors in individual records 
        # and possibly continue parsing in case of a broken record
        gb_rec = next(gb_rec_iter)
    except StopIteration:
        # not an error: input file is exhausted; we are done here
        break
    except Exception as ex:
        logger.log("Parser error in file ", args.input_file, newline=False)
        if gb_rec:
            logger.log(" after record ", gb_rec.id)
        else:
            # gb_rec is None --- we are in the beginning
            logger.log(" in the first record")
        logger.log("Exception details: ", repr(ex))
        # in case of a parse error we need to obtain a new iterator 
        # to continue parsing
        gb_rec_iter = SeqIO.parse(gb_handle, "genbank")
        continue
    else:
        # record has been read successfully;
        # no exception has been raised; proceed normally
        accno = remove_version(gb_rec.id)
        fna_handle.write(">{}\n{}\n".format(accno, str(gb_rec.seq)))
        for ftr in gb_rec.features:
            if ftr.type not in ['CDS', 'ncRNA']:
                continue
            gene = ftr.qualifiers['product'][0]
            if gene.isspace() or not gene:
                continue
            gene = gene.replace(' ', '.')
            if args.prefix:
                gene = args.prefix + '.' + gene
            for n, splice in enumerate(ftr.location.parts, 1):
                start = int(splice.start) + 1
                end = int(splice.end)
                strand = "-" if splice.strand == -1 else "+"
                attr = 'exon_number "{}"; gene_id "{}";'.format(n, gene)
                gtf_line = '{}\tgb2gtf\texon\t{}\t{}\t.\t{}\t.\t{}\n'.format(
                    accno, start, end, strand, attr)
                gtf_handle.write(gtf_line)

