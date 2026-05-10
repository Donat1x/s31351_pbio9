# Album number: s31351
# Date: 2026-05-10
# Description: Random DNA sequence generator in FASTA format

from random import randint


def generate_sequence (length: int) -> str:
    """Returns a random DNA sequence of the specified length."""
    nucleotides = ["A", "C", "G", "T"]
    random_sequence = ""
    for i in range(length):
        if len(random_sequence) != 0 and len(random_sequence.replace("\n", "")) % 80 == 0:
            random_sequence += "\n"
        random_number = randint(0, len(nucleotides) - 1)
        random_sequence += nucleotides[random_number]
    return random_sequence


def calculate_stats (sequence: str) -> dict :
    """Returns a dictionary of sequence statistics.
Keys: "A", "C", "G", "T" ( float values , %),
           "GC" ( float value , %)."""
    clean_sequence = sequence.replace("\n", "")
    all_len = len(clean_sequence)
    counts = {"A": 0, "G": 0, "C": 0, "T": 0}
    for nucleotide in clean_sequence:
        if nucleotide in counts:
            counts[nucleotide] += 1
    stats = {}
    for key in counts:
        stats[key] = round((counts[key] / all_len) * 100, 2)
    stats["GC"] = round(stats["G"] + stats["C"], 2)
    return stats


def insert_name (sequence: str, name: str) -> str:
    """Inserts a name at a random position in the sequence."""
    name_lower = name.lower()
    random_position = randint(0, len(sequence))
    return sequence[:random_position] + name_lower + sequence[random_position:]

def format_fasta ( seq_id : str , description : str ,
                 sequence: str, line_width : int = 80) -> str:
    """Returns a formatted FASTA record as a string."""
    header = f">{seq_id}"
    # line_width nie wykorzystuje się w funkcji bo generate sequence juz dodaje \n kazde 80 linii
    if description:
        header += f" {description}"

    return header + "\n" + sequence + "\n"
def validate_positive_int (prompt: str,
                          min_val : int = 1,
                          max_val : int = 100_000) -> int:
    """Gets an integer from the user in a range.
In case of an error, repeats the question."""
    while True:
        user_input = input(prompt)
        try:
            value = int(user_input)
            if min_val <= value <= max_val:
                return value
            else:
                print(f"Error: value must be an integer in the range [{min_val}, {max_val}].")
        except ValueError:
            print(f"Error: value must be an integer in the range [{min_val}, {max_val}].")

def validate_seq_id(prompt: str) -> str:
    """Keeps asking until user gives an ID with no whitespace."""
    while True:
        seq_id = input(prompt)
        if " " not in seq_id and len(seq_id) > 0:
            return seq_id
        print("Error: ID cannot contain whitespace and cannot be empty.")   

def complement(sequence: str) -> str: # 1st additional functions
    """Returns the complementary DNA strand.
    A<->T and C<->G, newlines are preserved."""
    complement_map = {"A": "T", "T": "A", "C": "G", "G": "C"}
    result = ""
    for nucleotide in sequence:
        if nucleotide == "\n":
            result += "\n" 
        elif nucleotide in complement_map:
            result += complement_map[nucleotide]
        else:
            result += nucleotide  
    return result        

def reverse_complement(sequence: str) -> str:
    """Returns the reverse complementary DNA strand.
    First complements, then reverses (ignoring newlines)."""
    clean = sequence.replace("\n", "")
    comp_map = {"A": "T", "T": "A", "C": "G", "G": "C"}
    result = ""
    for nucleotide in reversed(clean):
        if nucleotide in comp_map:
            result += comp_map[nucleotide]
        else:
            result += nucleotide  
    return result 

def transcribe(sequence: str) -> str: # 2nd additional function
    """Transcribes DNA sequence to mRNA by replacing T with U.
    Preserves newlines and lowercase name letters."""
    return sequence.replace("T", "U")

def sliding_window_gc(sequence: str, window_size: int, step: int = 1) -> list: # 3rd additional functions     
    """Calculates GC content in a sliding window along the sequence.
    Returns a list of tuples (start_position, gc_content).
    start_position is 1-indexed (biological convention)."""
    clean = sequence.replace("\n", "")
    results = []
    for i in range(0, len(clean) - window_size + 1, step):
        window = clean[i:i + window_size]
        gc_count = window.count("G") + window.count("C")
        gc_percent = round((gc_count / window_size) * 100, 2)
        results.append((i + 1, gc_percent)) 
    return results


def save_sliding_window_csv(results: list, filename: str) -> None:
    """Saves sliding window GC content results to a CSV file."""
    with open(filename, "w") as f:
        f.write("start_position,gc_content\n")  
        for start_pos, gc_content in results:
            f.write(f"{start_pos},{gc_content}\n")

def search_motif(sequence: str, motif: str) -> list: # 4th additional function
    """Searches for all occurrences of a motif in the sequence.
    Returns a list of positions (1-indexed, biological convention)."""
    clean_sequence = sequence.replace("\n", "")
    positions = []
    for i in range(len(clean_sequence) - len(motif) + 1):
        if clean_sequence[i:i + len(motif)] == motif:
            positions.append(i + 1)  
    return positions

def main ():
    length = validate_positive_int("Enter sequence length: ")
    seq_id = validate_seq_id("Enter sequence ID: ")
    description = input("Enter a description of the sequence: ")
    name = input("Enter your name: ")

    sequence = generate_sequence(length)
    stats = calculate_stats(sequence)       
    sequence = insert_name(sequence, name)   

    fasta = format_fasta(seq_id, description, sequence)

    filename = f"{seq_id}.fasta"
    with open(filename, "w") as f:
        f.write(fasta)

    print(f"\nSequence saved to file: {filename}")
    print(f"\nSequence statistics (n={length}):")
    for key in ["A", "C", "G", "T"]:
        print(f"{key}: {stats[key]:.2f}%")
    print(f"GC-content: {stats['GC']:.2f}%")

    print(f"\nSample contents of the {filename} file:")
    print(fasta)

    # Motif search
    motif = input("\nEnter motif to search for (or press Enter to skip): ")
    if motif:
        positions = search_motif(sequence, motif)
        if positions:
            print(f"Motif '{motif}' found at positions: {positions}")
        else:
            print(f"Motif '{motif}' not found in sequence.")

    # Complement and reverse complement
    comp = complement(sequence)
    rev_comp = reverse_complement(sequence)
    print(f"\nComplementary strand:\n{comp}")
    print(f"\nReverse complementary strand:\n{rev_comp}")

    # Transcription
    mrna = transcribe(sequence)
    print(f"\nmRNA sequence:\n{mrna}")

    # Append complement, reverse complement and mRNA to fasta file
    with open(filename, "a") as f:
        f.write(format_fasta(seq_id + "_complement", "Complementary strand", comp))
        f.write(format_fasta(seq_id + "_reverse_complement", "Reverse complementary strand", rev_comp))
        f.write(format_fasta(seq_id + "_mRNA", "In silico transcription", mrna))

    # Sliding window GC analysis
    window_size = validate_positive_int("\nEnter window size for GC analysis: ", min_val=1, max_val=length)
    step = validate_positive_int("Enter step size: ", min_val=1, max_val=length)
    window_results = sliding_window_gc(sequence, window_size, step)
    csv_filename = f"{seq_id}_gc_window.csv"
    save_sliding_window_csv(window_results, csv_filename)
    print(f"Sliding window GC content saved to: {csv_filename}")
    print("First 5 results:")
    for row in window_results[:5]:
        print(f"  position {row[0]}: {row[1]}%")


if __name__ == "__main__":
    main ()
 