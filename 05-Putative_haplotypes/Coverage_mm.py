import pysam
import pandas as pd
import os
import sys
from collections import defaultdict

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

# =============================================================================
# FUNCTIONS
# ===========================================================================
# bam_dir = "/home/marnuesa/Documentos/Cucumber_HSVd/Results/01-Viroid_alignment/03-SE_longreads_BW2/01-Sam_files"
# output_root = "/home/marnuesa/Documentos/Cucumber_HSVd/Results/04-Putative_haplotypes/01-Coverage_mm_per_sample"
# ref_length = int(297)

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

    nb_dir = os.path.join(output_root, "00-Number_bases")
    pos_dir = os.path.join(output_root, "01-Position_counts")
    ct_dir = os.path.join(output_root, "02-Confusion_tables")

    os.makedirs(nb_dir, exist_ok=True)
    os.makedirs(pos_dir, exist_ok=True)
    os.makedirs(ct_dir, exist_ok=True)


    # =========================================================
    # Samples
    # =========================================================

    sample_names = [
        "HED1",
        "HED2",
        "HEE1",
        "HEE4",
        "HEF3",
        "HEF4",
        "LHED1",
        "LHED2"
    ]


    # =========================================================
    # Confusion matrices
    # =========================================================

    confusion = {
        sample: {
            rb: {qb: 0 for qb in BASES}
            for rb in BASES
        }
        for sample in sample_names
    }


    # =========================================================
    # Coverage per position
    # =========================================================

    coverage = {
        sample: {
            pos: 0
            for pos in range(ref_length)
        }
        for sample in sample_names
    }


    # =========================================================
    # Mutation type per sequence
    # =========================================================

    mut_type = {}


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

            # Only reverse reads
            if not read.is_reverse:
                continue

            query_seq = read.query_sequence
            query_name = read.query_name

            if query_seq is None:
                continue

            # Skip reads with N
            if "N" in query_seq.upper():
                continue

            # Skip reads shorter than 110 nt
            if len(query_seq) < 110:
                continue

            query_strand = "-"


            # Alignment information
            aligned_pairs = read.get_aligned_pairs(
                with_seq=True,
                matches_only=False
            )


            # Changes detected for this read
            dicc_changes = {
                "mm": [],
                "del": [],
                "ins": [],
                "mm_type": [],
                "ins_base": []
            }

            rpos_prev = None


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

                        # Count this insertion position only once
                        if ins_pos not in dicc_changes["ins"]:
                            coverage[sample_name][norm_pos] += 1

                        dicc_changes["ins"].append(
                            ins_pos
                        )

                        read_base = (
                            query_seq[qpos]
                            .upper()
                            .replace("T", "U")
                        )

                        dicc_changes["ins_base"].append(
                            read_base
                        )

                # ---------------------------------------------
                # Deletions
                # ---------------------------------------------

                elif qpos is None and rpos is not None:

                    norm_pos = rpos % ref_length

                    dicc_changes["del"].append(
                        norm_pos + 1
                    )

                    rpos_prev = rpos

                    coverage[sample_name][norm_pos] += 1


                # ---------------------------------------------
                # Match / mismatch
                # ---------------------------------------------

                elif (
                    qpos is not None
                    and rpos is not None
                    and ref_base is not None
                ):

                    norm_pos = rpos % ref_length

                    read_base = (
                        query_seq[qpos]
                        .upper()
                        .replace("T", "U")
                    )

                    ref_base = (
                        ref_base
                        .upper()
                        .replace("T", "U")
                    )


                    if read_base != ref_base:

                        dicc_changes["mm"].append(
                            norm_pos + 1
                        )

                        dicc_changes["mm_type"].append(
                            f"{ref_base}>{read_base}"
                        )

                        confusion[sample_name][ref_base][read_base] += 1
                        coverage[sample_name][norm_pos] += 1

                    else:

                        confusion[sample_name][ref_base][read_base] += 1
                        coverage[sample_name][norm_pos] += 1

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

            mut_type.setdefault(sample_name, {})

            mut_type[sample_name][query_name] = changes_copy


        samfile.close()


        # =====================================================
        # Save number bases
        # =====================================================

        table_sample = mut_type[sample_name]

        df_sequences = BuildChangesDataframe(
            table_sample
        )

        out_path = os.path.join(
            nb_dir,
            f"{sample_name}_number_bases.tsv"
        )

        df_sequences.to_csv(
            out_path,
            sep="\t",
            index=False
        )

        print(
            f"✅ Saved number_bases for {sample_name}: "
            f"{out_path}"
        )


        # =====================================================
        # Save confusion matrix
        # =====================================================

        matrix = [
            [
                confusion[sample_name][rb][qb]
                for qb in BASES
            ]
            for rb in BASES
        ]

        df_conf = pd.DataFrame(
            matrix,
            index=BASES,
            columns=BASES
        )

        out_path = os.path.join(
            ct_dir,
            f"{sample_name}_confusion_matrix.tsv"
        )

        df_conf.to_csv(out_path,sep="\t")

        print(
            f"✅ Confusion matrix saved for {sample_name}: "
            f"{out_path}"
        )


        # =====================================================
        # Save coverage
        # =====================================================

        df_cov = pd.DataFrame(
            {
                "Position": [
                    pos + 1
                    for pos in range(ref_length)
                ],
                "coverage": [
                    coverage[sample_name][pos]
                    for pos in range(ref_length)
                ],
            }
        )

        out_path = os.path.join(
            pos_dir,
            f"{sample_name}_position_coverage.tsv"
        )

        df_cov.to_csv(
            out_path,
            sep="\t",
            index=False
        )

        print(
            f"✅ Coverage table saved for {sample_name}: "
            f"{out_path}"
        )


if __name__ == "__main__":
    main()