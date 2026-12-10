#!/usr/bin/env python3
import sys
import os
import re

def CheckArguments():
    if len(sys.argv) != 5:
        print(f"Usage: python3 {sys.argv[0]} <sam_file> <fastq_file> <reference_fasta> <output_dir>")
        sys.exit(1)

    sam_file = sys.argv[1]
    fastq_file = sys.argv[2]
    reference_fasta = sys.argv[3]
    output_dir = sys.argv[4]

    if not os.path.exists(sam_file):
        print(f"❌ Error: The SAM file '{sam_file}' does not exist or is not a valid file.")
        sys.exit(1)

    if not os.path.exists(fastq_file):
        print(f"❌ Error: The FASTA file '{fastq_file}' does not exist or is not a valid file.")
        sys.exit(1)

    if not os.path.isfile(reference_fasta):
        print(f"❌ Error: The FASTA file '{reference_fasta}' does not exist or is not a valid file.")
        sys.exit(1)

    if not os.path.isdir(output_dir):
        print(f"Creating output directory: '{output_dir}'")

    print("✅ Correct arguments.")
    return sam_file, fastq_file, reference_fasta, output_dir

def FastqtoDicc(file):
    dicc = {}
    with open(file, 'r') as f:
        while True:
            header = f.readline().strip()
            if not header:
                break  # EOF

            seq = f.readline().strip().upper().replace("T", "U")
            plus = f.readline().strip()
            qual = f.readline().strip()

            seq_id = header[1:].split()[0]  # quitar '@' y posibles descripciones

            dicc[seq_id] = [seq, len(seq)]

    return dicc

def RevCom(seq):
    complement = str.maketrans("ACGUacgu", "UGCAugca")
    return seq.translate(complement)[::-1]

def parse_cigar(cigar):
    """
    '10M2I5M' -> [(10, 'M'), (2, 'I'), (5, 'M')]
    """
    return [(int(length), op) for length, op in re.findall(r'(\d+)([MIDNSHP=X])', cigar)]

def ExtractSeqIDtoDicc(sam, dicc):
    """
      {seq_id: [seq, length, start_pos, cigar]}
    """
    complete_dicc = {}
    with open(sam, 'r') as s:
        for line in s:
            if line.startswith("@"):
                continue
            fields = line.strip().split("\t")
            seq_id = fields[0]
            start_pos = fields[3]
            cigar = parse_cigar(fields[5])

            if seq_id not in dicc:
                continue

            seq = dicc[seq_id][0]       # secuencia original (tal cual en el fasta)
            seq_orient = RevCom(seq)
            length = dicc[seq_id][1]
            
            complete_dicc[seq_id] = [seq_orient, length, start_pos, cigar]

    return complete_dicc

def ReferencetoString(fasta):
    reference_seq = ""
    with open(fasta, 'r') as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                continue
            reference_seq += line.upper().replace("T", "U")
    return reference_seq

def ExtractStartSeq(seq,start, len_ref,cigar = None):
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
    
def AddReferenceSeq(reference_seq,start, len_seq):
    n_nt = len(reference_seq) - len_seq
    middle_seq = reference_seq[start:(start + n_nt)]
    return middle_seq

def ExtractEndSeq(seq,n_start):
    end_seq = seq[:n_start]
    return end_seq

if __name__ == "__main__":

    sam_file, fastq_file, reference_fasta, output_dir = CheckArguments()

    idseq_dicc = FastqtoDicc(fastq_file)
    idseqpos_dicc = ExtractSeqIDtoDicc(sam_file,idseq_dicc)
    reference_seq = ReferencetoString(reference_fasta)

    completeseq_dicc = {}
    orig_len_info = {}

    for id in idseqpos_dicc.keys():

        seq = idseqpos_dicc[id][0]           
        len_query_seq = idseqpos_dicc[id][1]  
        pos_start = int(idseqpos_dicc[id][2]) - 1
        cigar = idseqpos_dicc[id][3]

        end = pos_start + len_query_seq
        len_ref = len(reference_seq)
    
        if any(op == "I" for _, op in cigar) or any(op == "D" for _, op in cigar):
            suma_ID = sum(length if op == "I" else -length for length, op in cigar if op in ("I", "D"))
            end -= suma_ID

            if pos_start == 0 or pos_start == 297:
                if pos_start == 297:
                    end_norm = end - len_ref
                    end_seq = reference_seq[end_norm:] 
                else:
                    end_seq = reference_seq[end:]
                completeseq_dicc[id] = seq + end_seq
            
            elif end > len_ref:
                
                if pos_start < 297:
                    start_seq, n_start,id_start= ExtractStartSeq(seq,pos_start, len_ref,cigar)
                    middle_seq = AddReferenceSeq(reference_seq, (len(start_seq) - id_start), (len_query_seq - (suma_ID)))
                    end_seq = ExtractEndSeq(seq,n_start)
                    completeseq_dicc[id] = start_seq + middle_seq + end_seq
                
                else:
                    pos_norm = pos_start - len_ref
                    end_norm = end - len_ref

                    start_seq = reference_seq[:pos_norm]                   
                    end_seq = reference_seq[end_norm:]
                    completeseq_dicc[id] = start_seq + seq + end_seq
            else:
                if end == len_ref:
                    start_seq = reference_seq[:pos_start]
                    completeseq_dicc[id] = start_seq + seq
                else:
                    start_seq = reference_seq[:pos_start]
                    end_seq = reference_seq[end:]
                    completeseq_dicc[id] = start_seq + seq + end_seq

        else:
            if pos_start == 0 or pos_start == 297:
                if pos_start == 297:
                    end_norm = end - len_ref
                    end_seq = reference_seq[end_norm:] 
                else:
                    end_seq = reference_seq[end:]
                completeseq_dicc[id] = seq + end_seq
            
            elif end > len_ref:
                
                if pos_start < 297:
                    start_seq, n_start,id_start= ExtractStartSeq(seq,pos_start, len_ref)
                    middle_seq = AddReferenceSeq(reference_seq, (len(start_seq) - id_start), len_query_seq)
                    end_seq = ExtractEndSeq(seq,n_start)
                    completeseq_dicc[id] = start_seq + middle_seq + end_seq
                
                else:
                    pos_norm = pos_start - len_ref
                    end_norm = end - len_ref

                    start_seq = reference_seq[:pos_norm]                   
                    end_seq = reference_seq[end_norm:]
                    completeseq_dicc[id] = start_seq + seq + end_seq
            else:
                if end == len_ref:
                    start_seq = reference_seq[:pos_start]
                    completeseq_dicc[id] = start_seq + seq
                else:
                    start_seq = reference_seq[:pos_start]
                    end_seq = reference_seq[end:]
                    completeseq_dicc[id] = start_seq + seq + end_seq

        orig_len_info[id] = len_query_seq

    # === 4 SALIDAS ===
    output_all = os.path.join(output_dir, "Reframed_sequences.fasta")

    with open(output_all, 'w') as f_all:

        for id, full_seq in completeseq_dicc.items():
            orig_len = orig_len_info.get(id, 0)

            # 1) Todas las secuencias (reframed)
            f_all.write(f">{id}\n{full_seq}\n")