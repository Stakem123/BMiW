def count_at_lines(fname):
    line_counter = 0

    with open(fname, "r") as f:
        for _ in f:
            line_counter += 1

    return line_counter / 4



file_list = ["IL_1.fastq", "IL_2.fastq", "NP.fastq"]
sum_reads = 0

for fn in file_list:
    current_reads = count_at_lines(fn)
    if current_reads is not None:
        print(f"{fn}: {int(current_reads)} odczytow")
        sum_reads = sum_reads + current_reads

print(f"Suma odczytów z plików jest rowna: {int(sum_reads)}")

def nanopore_stats_fastq(path):
    lens = []
    bases_sum = 0

    with open(path, "r") as raw:
        for idx, ln in enumerate(raw, 1):
            if idx % 4 == 2:
                seq_line = ln.strip()
                seq_len = len(seq_line)

                lens.append(seq_len)
                bases_sum += seq_len

    avg_length = bases_sum / len(lens) if lens else 0

    lens.sort()
    size_of_list = len(lens)

    if size_of_list % 2 == 1:
        median_val = lens[size_of_list // 2]
    else:
        mid1 = lens[size_of_list // 2 - 1]
        mid2 = lens[size_of_list // 2]
        median_val = (mid1 + mid2) / 2

    return bases_sum, avg_length, median_val


np_total, np_avg, np_median = nanopore_stats_fastq("NP.fastq")

print(f"Calkowita liczba nukleotydow: {np_total}")
print(f"Srednia dlugosc odczytu: {np_avg}")
print(f"Mediana dlugosci odczytu: {np_median}")


def gc_content_fastq(fname):
    gc_count = 0
    all_bases = 0

    with open(fname, "r") as h:
        for ix, ln in enumerate(h, 1):
            if ix % 4 == 2:
                seq = ln.strip().upper()

                g_here = seq.count("G")
                c_here = seq.count("C")
                gc_count += (g_here + c_here)

                all_bases += len(seq)

    if all_bases == 0:
        return 0.0

    percent = (gc_count / all_bases) * 100
    return percent


print("\n--- Zawartosc GC w plikach ---")
for fn in file_list:
    gc_val = gc_content_fastq(fn)
    print(f"{fn}: {gc_val:.2f}% GC")
