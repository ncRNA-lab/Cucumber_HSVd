import pysam
import pandas as pd
import os
from collections import defaultdict
import sys

# =============================================================================
# INPUT ARGUMENTS
# =============================================================================

if len(sys.argv) != 4:
    sys.exit(
        "Usage: python script.py "
        "<bam_dir> <output_root> <ref_length>"
    )

bam_dir = sys.argv[1]
output_root = sys.argv[2]
ref_length = int(sys.argv[3])


# =============================================================================
# CHECK INPUTS
# =============================================================================

if not os.path.isdir(bam_dir):
    sys.exit(f"ERROR: Input directory does not exist: {bam_dir}")

# =============================================================================
# CREATE OUTPUT DIRECTORY
# =============================================================================

os.makedirs(
    output_root,
    exist_ok=True
)

# bam_dir = "/home/marnuesa/Documentos/Cucumber_HSVd/Results/08-NCBI_align/01-Alignment_dim/04-Bam_files"
# output_root = "/home/marnuesa/Documentos/Cucumber_HSVd/Results/08-NCBI_align/01-Alignment_dim/02-Frequency_table"
# ref_length = 297  # original viroid length




def list_or_none(lst):
    if not lst:
        return None
    return ",".join(str(p) for p in lst)

def BuildChangesDataframe(count_table):
    """
    Expects count_table[SeqID] to have:

        [
            Sequence,   # 0
            Length,     # 1
            Strand,     # 2 
            mm,         # 3 
            ins,        # 4
            del,        # 5
            mm_type     # 6
            ins_base    # 7
        ]

    Returns a DataFrame with columns:
        SeqID, Sequence, Strand,
        length, mm, del, ins, mm_base_change, ins_base
    """

    rows = []

    for query_name, data in count_table.items():
        if len(data) < 8:
            raise ValueError(
                f"count_table[{query_name}] does not have enough elements, has {len(data)}"
            )

        Sequence = data["sequence"]        
        Length = data["len"]
        Strand = data["strand"]
        mm_list =  data["mm"]
        ins_list =  data["ins"]
        del_list =  data["del"]
        mm_type_list =  data["mm_type"]
        ins_base_list = data["ins_base"]

        try:
            length_val = int(Length)
        except Exception:
            length_val = len(Sequence) if isinstance(Sequence, str) else None

        row = {
            "SeqID": query_name,
            "Sequence": Sequence,
            "Strand": Strand,
            "length": length_val,
            "mm": list_or_none(mm_list),
            "del": list_or_none(del_list),
            "ins": list_or_none(ins_list),
            "mm_base_change": list_or_none(mm_type_list),
            "ins_base":list_or_none(ins_base_list)
        }

        rows.append(row)

    df_bases = pd.DataFrame(
        rows,
        columns=[
            "SeqID",
            "Sequence",
            "Strand",
            "length",
            "mm",
            "del",
            "ins",
            "mm_base_change",
            "ins_base"
        ],
    )

    return df_bases


# =============================================================================
# MAIN
# ===========================================================================

def main():
    BASES = ["A", "C", "G", "U"]

    # =========================================================
    # Output directories
    # =========================================================

    cond_names = {
        "all": "All_sequences",
        "forward": "Forward_only",
        "reverse": "Reverse_only"}

    cond_paths = {}
    for cond, cname in cond_names.items():
        base_dir = os.path.join(output_root, cname)
        nb_dir = os.path.join(base_dir, "00-Number_bases")
        pos_dir = os.path.join(base_dir, "01-Position_counts")
        ct_dir = os.path.join(base_dir, "02-Confusion_tables")

        os.makedirs(nb_dir, exist_ok=True)
        os.makedirs(pos_dir, exist_ok=True)
        os.makedirs(ct_dir, exist_ok=True)

        cond_paths[cond] = {"base": base_dir,"nb": nb_dir,"pos": pos_dir,"ct": ct_dir}

    # =========================================================
    # Samples
    # =========================================================
        
    sample_names = ["HSVd_ncbi"]

    # =========================================================
    # Confusion matrices
    # =========================================================

    conditions = list(cond_names.keys())
    confusion_cond = {
        cond: {
            sample: {rb: {qb: 0 for qb in BASES} for rb in BASES}
            for sample in sample_names
        }
        for cond in conditions
    }

    # =========================================================
    # Coverage per position
    # =========================================================

    coverage_cond = {
        cond: {
            sample: {pos: 0 for pos in range(ref_length)}
            for sample in sample_names
        }
        for cond in conditions
    }


    # =========================================================
    # Mutation type per sequence
    # =========================================================

    mut_type_cond = {}

    # =========================================================
    # Iterate over BAMs
    # =========================================================

    for filename in os.listdir(bam_dir):

        if not filename.endswith(".sorted.bam"):
            continue

        bam_path = os.path.join(bam_dir, filename)
        sample_name = filename.replace(".sorted.bam", "")

        if sample_name not in sample_names:
            print(f"⚠️ Skipping unknown sample: {sample_name}")
            continue
    
        print(f"🔍 Processing: {sample_name}")

        samfile = pysam.AlignmentFile(bam_path, "rb")

        # =====================================================
        # Process reads
        # =====================================================

        for read in samfile.fetch():
            if read.is_unmapped:
                continue

            query_seq = read.query_sequence
            query_name = read.query_name

            # Skip reads with N and 110 nt seq
            if "N" in query_seq.upper():
                continue
            if len(query_seq) < 110:
                continue

            is_reverse = read.is_reverse
            is_forward = not is_reverse
            query_strand = "-" if read.is_reverse else "+"

            # Alignment info
            aligned_pairs = read.get_aligned_pairs(with_seq=True, matches_only=False)

            # Changes detected for this read (same for all conditions where it applies)
            dicc_changes = {
                "mm": [],
                "del": [],
                "ins": [],
                "mm_type": [],
                "ins_base": []
            }      
            
            rpos_prev = None

            # Which conditions does this read contribute to?
            cond_applies = {
                        "all": True,
                        "forward": is_forward,
                        "reverse": is_reverse}
            
            # =================================================
            # Process aligned positions
            # =================================================
            for qpos, rpos, ref_base in aligned_pairs:

                # ---------------------------------------------
                # Insertions
                # ---------------------------------------------

                if qpos is not None and rpos is None:

                    if rpos_prev is not None:

                        norm_pos = rpos_prev % ref_length
                        ins_pos = norm_pos + 1

                        dicc_changes["ins"].append(ins_pos)
                            
                        read_base = (
                            query_seq[qpos]
                            .upper()
                            .replace("T", "U"))
                            
                        dicc_changes["ins_base"].append(read_base)

                        # sumar cobertura también en deleciones
                        for cond, ok in cond_applies.items():
                            if not ok:
                                continue
                            # Count this insertion position only once
                            if ins_pos not in dicc_changes["ins"]:
                                coverage_cond[cond][sample_name][norm_pos] += 1


                # ---------------------------------------------
                # Deletions
                # ---------------------------------------------
                                
                elif qpos is None and rpos is not None:

                    norm_pos = rpos % ref_length

                    dicc_changes["del"].append(norm_pos + 1)

                    rpos_prev = rpos

                    # sumar cobertura también en deleciones
                    for cond, ok in cond_applies.items():
                        if not ok:
                            continue
                        coverage_cond[cond][sample_name][norm_pos] += 1

                # ---------------------------------------------
                # Match / mismatch
                # ---------------------------------------------
                        
                elif qpos is not None and rpos is not None and ref_base is not None:
                    norm_pos = rpos % ref_length
                    read_base = (query_seq[qpos].upper().replace("T", "U"))
                    ref_base = (ref_base.upper().replace("T", "U"))

                    if read_base != ref_base:
                        dicc_changes["mm"].append(norm_pos + 1)
                        dicc_changes["mm_type"].append(f"{ref_base}>{read_base}")

                        for cond, ok in cond_applies.items():
                            if not ok:
                                continue
                            confusion_cond[cond][sample_name][ref_base][read_base] += 1
                            coverage_cond[cond][sample_name][norm_pos] += 1

                    else:
                        for cond, ok in cond_applies.items():
                            if not ok:
                                continue
                            confusion_cond[cond][sample_name][ref_base][read_base] += 1
                            coverage_cond[cond][sample_name][norm_pos] += 1

                    rpos_prev = rpos


            # =================================================
            # Sort mutations by genomic position
            # =================================================

            mm_sorted = sorted(
                zip(
                    dicc_changes["mm"],
                    dicc_changes["mm_type"]
                )
            )

            dicc_changes["mm"] = [
                pos
                for pos, change in mm_sorted
            ]

            dicc_changes["mm_type"] = [
                change
                for pos, change in mm_sorted
            ]

            if len(dicc_changes["ins"]) > 1:
            # Group insertion bases belonging to the same position
                ins_grouped = {}

                for pos, base in zip(
                    dicc_changes["ins"],
                    dicc_changes["ins_base"]
                ):
                    if pos not in ins_grouped:
                        ins_grouped[pos] = []

                    ins_grouped[pos].append(base)


                # Sort insertion events by genomic position
                ins_sorted = sorted(ins_grouped.items())


                # Store each insertion position only once
                dicc_changes["ins"] = [
                    pos
                    for pos, bases in ins_sorted
                ]


                # Join all inserted bases at the same position
                dicc_changes["ins_base"] = [
                    "".join(bases)
                    for pos, bases in ins_sorted
                ]


            dicc_changes["del"] = sorted(
                dicc_changes["del"]
            )
            
            # =================================================
            # Store read information
            # =================================================

            for cond, ok in cond_applies.items():
                if not ok:
                    continue

                changes_copy = {
                    "sequence": query_seq.upper().replace("T", "U"),
                    "len": len(query_seq),
                    "strand": query_strand,
                    "mm": list(dicc_changes["mm"]),
                    "del": list(dicc_changes["del"]),
                    "ins": list(dicc_changes["ins"]),
                    "mm_type": list(dicc_changes["mm_type"]),
                    "ins_base": list(dicc_changes["ins_base"])
                }

                mut_type_cond.setdefault(cond, {})
                mut_type_cond[cond].setdefault(sample_name, {})
                mut_type_cond[cond][sample_name][query_name] = changes_copy
            
        samfile.close()

        # =====================================================
        # Save number bases
        # =====================================================

        for cond in conditions:

            # =====================================================
            # Save number bases
            # =====================================================

            table_cond = mut_type_cond[cond][sample_name]

            df_sequences = BuildChangesDataframe(table_cond)
            out_path = os.path.join(
                cond_paths[cond]["nb"], f"{sample_name}_number_bases.tsv"
            )
            df_sequences.to_csv(out_path,sep= "\t", index=False)
            print(f"✅ Saved number_bases for {sample_name} ({cond}): {out_path}")

            # =====================================================
            # Save confusion matrix
            # =====================================================

            paths = cond_paths[cond]

            matrix = [
                [confusion_cond[cond][sample_name][rb][qb] for qb in BASES]
                for rb in BASES
            ]
            df_conf = pd.DataFrame(matrix, index=BASES, columns=BASES)
            out_path = os.path.join(
                paths["ct"], f"{sample_name}_confusion_matrix.tsv"
            )
            df_conf.to_csv(out_path,sep= "\t")
            print(f"✅ Confusion matrix saved for {sample_name} ({cond}): {out_path}")

            # =====================================================
            # Save coverage
            # =====================================================
            
            df_cov = pd.DataFrame(
                {
                    "Position": [pos + 1 for pos in range(ref_length)],
                    "coverage": [
                        coverage_cond[cond][sample_name][pos]
                        for pos in range(ref_length)
                    ],
                }
            )

            out_path = os.path.join(
                paths["pos"], f"{sample_name}_position_coverage.tsv"
            )

            df_cov.to_csv(out_path, sep= "\t", index=False)
            print(f"✅ Coverage table saved for {sample_name} ({cond}): {out_path}")


if __name__ == "__main__":
    main()
