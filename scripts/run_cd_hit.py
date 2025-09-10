import sys
from types import SimpleNamespace
import subprocess

genome_fasta_path = sys.argv[1]
output_path = sys.argv[2]
default_identity = .99

class Fasta(SimpleNamespace):
    name = ""
    seq = ""

    def __bool__(self):
        return bool(self.name) or bool(self.seq)
    
    def is_complete(self):
        return bool(self.name) and bool(self.seq)


def main():
    with open(genome_fasta_path, "r") as genome_fasta_file:
        fastas = parse_fasta_file(genome_fasta_file)
        print(fastas)
    
    max_length = max([len(fasta.seq) for fasta in fastas])
    absolute_dif_identity = (max_length - 60)/max_length
    identity = min(absolute_dif_identity, default_identity)
    identity = max(identity, .8)

    print(identity)

    run_cdhit(identity)

    
def run_cdhit(identity: float):
    subprocess.run(["cd-hit-est", "-T", "2", "-d", "0", "-c", str(identity), "-M", "10000", "-i", genome_fasta_path, "-o", output_path], check=True)

  
        

def parse_fasta_file(fasta_file):
    fastas = []
    current_fasta = Fasta()

    for line in fasta_file:
        print(line)
        if not line:
            continue

        if line.startswith(">"):
            if current_fasta:
                if not current_fasta.is_complete():
                    raise Exception("Invalid fasta, bailing out")    
                fastas.append(current_fasta)
            current_fasta = Fasta()
            current_fasta.name = line[1:]
            continue

        if current_fasta.seq != "":
            raise Exception("Parsing error")
        
        current_fasta.seq = line

    if current_fasta.is_complete():
        fastas.append(current_fasta)
    
    if len(fastas) == 0:
        raise Exception("No valid fastas")

    return fastas


    




if __name__ == "__main__":
    main()