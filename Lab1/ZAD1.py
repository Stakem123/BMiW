def count_at_lines(filename):
    count = 0
    try:
        with open(filename, 'r') as file:
            count = sum(1 for i in file) / 4
        return count
    except FileNotFoundError:
        print(f"Błąd: Plik '{filename}' nie został znaleziony.")
        return None
    except Exception as e:
        print(f"Błąd podczas odczytu pliku: {e}")
        return None


filenames = ["IL_1.fastq", "IL_2.fastq", "NP.fastq"]
total_reads = 0
for fname in filenames:
    result = count_at_lines(fname)
    if result is not None:
        print(f"{fname}: {int(result)} odczytów")
        total_reads += result

print(f"Suma odczytów z plików jest równa: {int(total_reads)}")

def nanopore_stats_fastq(filename):
    read_lengths = []
    total_bases = 0

    with open(filename, 'r') as f:
        for i, line in enumerate(f, 1):
            if i % 4 == 2:
                seq = line.strip()
                L = len(seq)
                read_lengths.append(L)
                total_bases += L

    if not read_lengths:
        raise ValueError("Brak odczytów w FASTQ.")

    avg_len = total_bases / len(read_lengths)

    read_lengths.sort()
    n = len(read_lengths)
    median_len = read_lengths[n//2] if n % 2 else (read_lengths[n//2 - 1] + read_lengths[n//2]) / 2

    return total_bases, avg_len, median_len


total_bases, avg_len, median_len = nanopore_stats_fastq("NP.fastq")

print(f"Całkowita liczba nukleotydów: {total_bases}")
print(f"Średnia długość odczytu: {avg_len}")
print(f"Mediana długośći odczytu: {median_len}")

