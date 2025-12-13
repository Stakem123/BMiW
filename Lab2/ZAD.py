from Bio import SeqIO
from statistics import median
light_gbff = "assembly_bakta_light.gbff"
full_gbff = "assembly_bakta_full.gbff"

for gb_path in [light_gbff, full_gbff]:
    known_cnt = 0
    unknown_cnt = 0
    cds_lengths = []
    for rec in SeqIO.parse(gb_path, "genbank"):
        feats = rec.features

        for feat in feats:
            if feat.type == "CDS":
                feat_len = len(feat)
                cds_lengths.append(feat_len)
                prod_name_list = feat.qualifiers.get("product", [""])
                prod_name = prod_name_list[0].strip().lower()

                if ("hypothetical" in prod_name
                    or "uncharacterized" in prod_name
                    or "unknown" in prod_name):
                    unknown_cnt += 1
                else:
                    known_cnt += 1
        med_len = median(cds_lengths)
    print(f"\n{gb_path} -> Znane={known_cnt}, Nieznane={unknown_cnt}, Mediana={med_len}")
