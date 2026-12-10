#!/usr/bin/env python3
import sys
import os
import re

def CheckArguments():
    """
    Check files and pathways of the input

    """    
    sam_path = "/home/marnuesa/Documentos/Cucumber_HSVd/Results/01-Viroid_alignment/03-SE_longreads_BW2/01-Sam_files"
    fasta_path = "/home/marnuesa/Documentos/Cucumber_HSVd/Results/01-Viroid_alignment/03-SE_longreads_BW2/02-Aligned_sequences"
    reference_fasta = "/home/marnuesa/Documentos/Cucumber_HSVd/Additional_info/Genome_viroid/HSVd_reference_forward.fasta"
    output_dir = "/home/marnuesa/Documentos/Cucumber_HSVd/Results/03-AMOVA/01-Reframe_w_Ns/01-All_sequences"
    output_dir_wo_indels = "/home/marnuesa/Documentos/Cucumber_HSVd/Results/03-AMOVA/01-Reframe_w_Ns/02-Wo-indels"
    output_dir_indels = "/home/marnuesa/Documentos/Cucumber_HSVd/Results/03-AMOVA/01-Reframe_w_Ns/03-Indels"


    if not os.path.exists(sam_path):
        print(f"❌ Error: The SAM file '{sam_path}' does not exist or is not a valid file.")
        sys.exit(1)

    if not os.path.exists(fasta_path):
        print(f"❌ Error: The FASTA file '{fasta_path}' does not exist or is not a valid file.")
        sys.exit(1)

    if not os.path.isfile(reference_fasta):
        print(f"❌ Error: The FASTA file '{reference_fasta}' does not exist or is not a valid file.")
        sys.exit(1)

    if not os.path.isdir(output_dir):
        os.makedirs(output_dir, exist_ok=True)
        print(f"Creating output directory: '{output_dir}'")

    if not os.path.isdir(output_dir_wo_indels):
        os.makedirs(output_dir_wo_indels, exist_ok=True)
        print(f"Creating output directory: '{output_dir_wo_indels}'")

    if not os.path.isdir(output_dir_indels):
        os.makedirs(output_dir_indels, exist_ok=True)
        print(f"Creating output directory: '{output_dir_indels}'")

    print("✅ Correct arguments.")
    return sam_path, fasta_path, reference_fasta, output_dir,output_dir_wo_indels, output_dir_indels

def FastqtoDicc(file):
    """
    Reads a FASTQ file and converts sequences into a dictionary.

    Each sequence identifier is used as a key, and the corresponding value
    contains the sequence and its length.

    Reads containing ambiguous nucleotides ('N') or sequences shorter than
    110 nucleotides are excluded.

    Parameters
    ----------
    file : str
        Path to the FASTQ file.

    Returns
    -------
    dict
        Dictionary with the format:
        {sequence_id: [sequence, sequence_length]}
    """
     
    dicc = {}
    with open(file, "r") as f:
        while True:
            header = f.readline().strip()
            if not header:  # EOF
                break

            seq = f.readline().strip().upper().replace("T", "U")
            plus = f.readline().strip()
            qual = f.readline().strip()

            seq_id = header[1:].split()[0]

            # ---- filter: not save if it has N or if it is shorter than 110 ----
            if "N" in seq.upper() or len(seq) < 110:
                continue

            dicc[seq_id] = [seq, len(seq)]

    return dicc

def RevCom(seq):
    """
    Generates the reverse complement of a nucleotide sequence.

    The function supports DNA/RNA nucleotide notation by converting
    A<->U and C<->G before reversing the sequence.

    Parameters
    ----------
    seq : str
        Input nucleotide sequence.

    Returns
    -------
    str
        Reverse complement sequence.
    """
    complement = str.maketrans("ACGU", "UGCA")
    return seq.translate(complement)[::-1]

def parse_cigar(cigar):
    """
    Parses a SAM CIGAR string into a list of operation-length tuples.

    Example:
        '10M2I5M' -> [(10, 'M'), (2, 'I'), (5, 'M')]

    Parameters
    ----------
    cigar : str
        CIGAR string from a SAM alignment.

    Returns
    -------
    list of tuples
        List containing alignment operations and their lengths.
    """
    return [(int(length), op) for length, op in re.findall(r'(\d+)([MIDNSHP=X])', cigar)]



def get_tag_int(fields, tag_prefix):
    """
    Extracts an integer value from a SAM optional alignment tag.

    Example:
        'NM:i:3' -> 3

    Parameters
    ----------
    fields : list
        SAM alignment fields.
    tag_prefix : str
        Prefix identifying the desired SAM tag.

    Returns
    -------
    int or None
        Integer value of the tag if present, otherwise None.
    """
    for f in fields[11:]:
        if f.startswith(tag_prefix):
            try:
                return int(f.split(":")[-1])
            except ValueError:
                return None
    return None


def ExtractSeqIDtoDicc(sam, dicc):
    """
    Extracts aligned sequences with mutations or indels from a SAM file.

    Sequences are oriented according to the alignment strand.

    Parameters
    ----------
    sam : str
        Path to the SAM alignment file.
    dicc : dict
        Dictionary containing sequence identifiers and raw sequences.

    Returns
    -------
    complete_dict
    """
    complete_dicc = {}
    with open(sam, 'r') as s:
        for line in s:
            if line.startswith("@"):
                continue
            fields = line.strip().split("\t")
            seq_id = fields[0]
            flag = fields[1]
            start_pos = fields[3]
            cigar = parse_cigar(fields[5])

            if seq_id not in dicc:
                continue

            raw_seq = dicc[seq_id][0]     
            length = dicc[seq_id][1]

            if flag == "16":  # reverse
                seq_orient = RevCom(raw_seq)
                strand_label = "reverse"
            else:             # forward
                seq_orient = raw_seq
                strand_label = "forward"

            complete_dicc[seq_id] = [seq_orient, length, start_pos, strand_label, cigar]

    return complete_dicc

def ReferencetoString(fasta):
    """
    Reads a FASTA file and returns the reference sequence as a single string.

    Parameters
    ----------
    fasta : str
        Path to the FASTA file.

    Returns
    -------
    str
        Reference nucleotide sequence.
    """
    reference_seq = ""
    with open(fasta, 'r') as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                continue
            reference_seq += line
    return reference_seq

def ExtractStartSeq(seq,start, len_ref,cigar = None):
    """
    Extracts the aligned portion of a sequence corresponding to the beginning
    of the reference sequence.

    The function adjusts the extracted position according to insertions and
    deletions described in the CIGAR string.

    Parameters
    ----------
    seq : str
        Query sequence.
    start : int
        Alignment start position in the reference.
    len_ref : int
        Reference sequence length.
    cigar : list of tuples, optional
        Parsed CIGAR operations.

    Returns
    -------
    tuple
        Contains:
        - extracted sequence
        - calculated starting position
        - insertion/deletion offset correction
    """
    ind_start = 0
    if cigar:
        pos_cig = 0 
        start_seq = len_ref - start
        for cig in cigar:
            if cig[1] == "I":
                if pos_cig < start_seq:
                    start_seq = start_seq + cig[0]
                else:
                    ind_start += cig[0]
                pos_cig -= cig[0]

            elif cig[1] == "D":
                if pos_cig < start_seq:
                    start_seq = start_seq - cig[0]
                else:
                    ind_start -= cig[0]
                pos_cig += cig[0]    

            elif cig[1] == "M":
                pos_cig += cig[0]
                    
        new_seq = seq[start_seq:]

    else:
        start_seq = len_ref - start
        new_seq = seq[start_seq:]

    return new_seq, start_seq, ind_start
    
def AddReferenceSeq(reference_seq, len_seq):
    """
    Creates a sequence of ambiguous nucleotides to fill the missing region
    between a shorter sequence and the reference length.

    Parameters
    ----------
    reference_seq : str
        Reference sequence.
    len_seq : int
        Length of the aligned sequence.

    Returns
    -------
    str
        String of 'N' characters representing missing nucleotides.
    """

    n_nt = len(reference_seq) - len_seq
    middle_seq = "N" * n_nt
    return middle_seq


def ExtractEndSeq(seq,n_start):
    """
    Extracts the terminal region of a sequence before a given position.

    Parameters
    ----------
    seq : str
        Input nucleotide sequence.
    n_start : int
        Number of nucleotides to extract from the beginning.

    Returns
    -------
    str
        Extracted sequence segment.
    """

    end_seq = seq[:n_start]
    return end_seq

if __name__ == "__main__":

    samples = ["HED1","HED2","HEE1", "HEE4", "HEF3", "HEF4", "LHED1", "LHED2"]
    sam_path, fasta_path, reference_fasta, output_dir, output_dir_wo_indels, output_dir_indels = CheckArguments()

    for sample in samples:
        
        # Load reads, alignments and reference sequence
        sam_file = sam_path + "/" + sample + ".sam"
        fasta_file = fasta_path  + "/" + sample + ".fastq"

        idseq_dicc = FastqtoDicc(fasta_file)
        idseqpos_dicc = ExtractSeqIDtoDicc(sam_file,idseq_dicc)
        reference_seq = ReferencetoString(reference_fasta)

        # Initialize dictionaries for reconstructed sequences and metadata
        completeseq_dicc = {}
        completeseq_dicc_total_wo_indel = {}
        completeseq_dicc_total_indel = {}
        strand_info = {}
        orig_len_info = {}

        for id in idseqpos_dicc.keys():

            # Extract alignment information for each read
            seq = idseqpos_dicc[id][0]           
            len_query_seq = idseqpos_dicc[id][1]  
            pos_start = int(idseqpos_dicc[id][2]) - 1
            strand = idseqpos_dicc[id][3]
            cigar = idseqpos_dicc[id][4]

            end = pos_start + len_query_seq
            len_ref = len(reference_seq)
        
            # Separate and reconstruct sequences with or without indels
            if any(op == "I" for _, op in cigar) or any(op == "D" for _, op in cigar):
                suma_ID = sum(length if op == "I" else -length for length, op in cigar if op in ("I", "D"))
                end -= suma_ID

                if pos_start == 0 or pos_start == 297:
                    if pos_start == 297:
                        end_norm = end - len_ref
                        end_seq = "N" * (len_ref - end_norm)  
                    else:
                        end_seq = "N" * (len_ref - end)
                    completeseq_dicc[id] = seq + end_seq
                    completeseq_dicc_total_indel[id] = seq + end_seq
                
                elif end > len_ref:
                    
                    if pos_start < 297:
                        start_seq, n_start,id_start= ExtractStartSeq(seq,pos_start, len_ref,cigar)
                        middle_seq = AddReferenceSeq(reference_seq, (len_query_seq - (suma_ID)))
                        end_seq = ExtractEndSeq(seq,n_start)
                        completeseq_dicc[id] = start_seq + middle_seq + end_seq
                        completeseq_dicc_total_indel[id] = start_seq + middle_seq + end_seq
                    
                    else:
                        pos_norm = pos_start - len_ref
                        end_norm = end - len_ref

                        start_seq = "N" * pos_norm                
                        end_seq = "N" * (len_ref - end_norm)  
                        completeseq_dicc[id] = start_seq + seq + end_seq
                        completeseq_dicc_total_indel[id] = start_seq + seq + end_seq
                else:
                    if end == len_ref:
                        start_seq = "N" * pos_start
                        completeseq_dicc[id] = start_seq + seq
                        completeseq_dicc_total_indel[id] = start_seq + seq
                    else:
                        start_seq = "N" * pos_start
                        end_seq = "N" * (len_ref - end) 
                        completeseq_dicc[id] = start_seq + seq + end_seq
                        completeseq_dicc_total_indel[id] = start_seq + seq + end_seq

            # Handle sequences without insertions or deletions
            else:

                if pos_start == 0 or pos_start == 297:
                    if pos_start == 297:
                        end_norm = end - len_ref
                        end_seq = "N" * (len_ref - end_norm)  
                    else:
                        end_seq =  "N" * (len_ref - end) 
                    completeseq_dicc[id] = seq + end_seq
                    completeseq_dicc_total_wo_indel[id] = seq + end_seq
                elif end > len_ref:
                    
                    if pos_start < 297:
                        start_seq, n_start,id_start= ExtractStartSeq(seq,pos_start, len_ref)
                        middle_seq = AddReferenceSeq(reference_seq, len_query_seq)
                        end_seq = ExtractEndSeq(seq,n_start)
                        completeseq_dicc[id] = start_seq + middle_seq + end_seq
                        completeseq_dicc_total_wo_indel[id] = start_seq + middle_seq + end_seq
                    else:
                        pos_norm = pos_start - len_ref
                        end_norm = end - len_ref

                        start_seq = "N" * pos_norm                
                        end_seq = "N" * (len_ref - end_norm) 
                        completeseq_dicc[id] = start_seq + seq + end_seq
                        completeseq_dicc_total_wo_indel[id] = start_seq + seq + end_seq
                else:
                    if end == len_ref:
                        start_seq = "N" * pos_start
                        completeseq_dicc[id] = start_seq + seq
                        completeseq_dicc_total_wo_indel[id] = start_seq + seq
                    else:
                        start_seq = "N" * pos_start
                        end_seq = "N" * (len_ref - end)
                        completeseq_dicc[id] = start_seq + seq + end_seq
                        completeseq_dicc_total_wo_indel[id] = start_seq + seq + end_seq

            # Store read metadata
            strand_info[id] = strand
            orig_len_info[id] = len_query_seq

        # Generate FASTA files for all sequences, forward reads, reverse reads and filtered reverse reads
        sample_dir = os.path.join(output_dir, sample)
        os.makedirs(sample_dir, exist_ok=True)

        output_all = os.path.join(sample_dir, "Reframed_sequences_all.fasta")
        output_forward = os.path.join(sample_dir, "Reframed_sequences_forward.fasta")
        output_reverse = os.path.join(sample_dir, "Reframed_sequences_reverse.fasta")

        # Export reconstructed sequences
        # ===== All sequences ======
        with open(output_all, 'w') as f_all, \
            open(output_forward, 'w') as f_fwd, \
            open(output_reverse, 'w') as f_rev:

            for id, full_seq in completeseq_dicc.items():

                strand = strand_info.get(id, "unknown")
                orig_len = orig_len_info.get(id, 0)

                # 1) All sequences (reframed)
                f_all.write(f">{id}\n{full_seq}\n")

                # 2) Only forward
                if strand == "forward":
                    f_fwd.write(f">{id}\n{full_seq}\n")

                # 3) Only reverse
                if strand == "reverse":
                    f_rev.write(f">{id}\n{full_seq}\n")

  
        # ===== Only MM ======                  
        sample_dir = os.path.join(output_dir_wo_indels, sample)
        os.makedirs(sample_dir, exist_ok=True)

        output_all = os.path.join(sample_dir, "Reframed_sequences_all.fasta")
        output_forward = os.path.join(sample_dir, "Reframed_sequences_forward.fasta")
        output_reverse = os.path.join(sample_dir, "Reframed_sequences_reverse.fasta")

        with open(output_all, 'w') as f_all, \
            open(output_forward, 'w') as f_fwd, \
            open(output_reverse, 'w') as f_rev:

            for id, full_seq in completeseq_dicc_total_wo_indel.items():

                strand = strand_info.get(id, "unknown")
                orig_len = orig_len_info.get(id, 0)

                # 1) All sequences (reframed)
                f_all.write(f">{id}\n{full_seq}\n")

                # 2) Only forward
                if strand == "forward":
                    f_fwd.write(f">{id}\n{full_seq}\n")

                # 3) Only reverse
                if strand == "reverse":
                    f_rev.write(f">{id}\n{full_seq}\n")

        # ===== Only indels ======
        sample_dir = os.path.join(output_dir_indels, sample)
        os.makedirs(sample_dir, exist_ok=True)

        output_all = os.path.join(sample_dir, "Reframed_sequences_all.fasta")
        output_forward = os.path.join(sample_dir, "Reframed_sequences_forward.fasta")
        output_reverse = os.path.join(sample_dir, "Reframed_sequences_reverse.fasta")

        with open(output_all, 'w') as f_all, \
            open(output_forward, 'w') as f_fwd, \
            open(output_reverse, 'w') as f_rev:

            for id, full_seq in completeseq_dicc_total_indel.items():

                strand = strand_info.get(id, "unknown")
                orig_len = orig_len_info.get(id, 0)

                # 1) All sequences (reframed)
                f_all.write(f">{id}\n{full_seq}\n")

                # 2) Only forward
                if strand == "forward":
                    f_fwd.write(f">{id}\n{full_seq}\n")

                # 3) Only reverse
                if strand == "reverse":
                    f_rev.write(f">{id}\n{full_seq}\n")
