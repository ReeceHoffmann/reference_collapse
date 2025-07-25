from pathlib import Path
import json
from types import SimpleNamespace
from collections import Counter

cluster_path = "results/clusters"
reference_path = "input/reference.json"
output_path = "collapsed_reference.json"

sequences_whitelist = set()

class CollapseCounts(SimpleNamespace):
    collapsed_isolates = 0
    reference_isolates = 0
    collapsed_sequences = 0
    reference_sequences = 0
    representative_sequences = 0

counts = CollapseCounts()


def main():
    

    for path in Path(cluster_path).iterdir():
        sequences_whitelist.update(parse_fasta(path/"clustered.fa"))

    with open(reference_path) as ref_f:
        reference = json.load(ref_f)

    reference = collapse_reference(reference)

    check_duplicates(reference)

    reference = dedupe_sequence_ids(reference)

    check_duplicates(reference)

    with open(output_path, "w") as output_f:
        json.dump(reference, output_f)

    print(counts)



def collapse_reference(reference: dict):
    for otu in reference["otus"]:
            collapsed_isolates = []

            for isolate in otu["isolates"]:
                counts.reference_isolates += 1
                counts.reference_sequences += len(isolate["sequences"])
                
                if isolate["default"]:
                    collapsed_isolates.append(isolate)
                    continue

                for sequence in isolate["sequences"]:
                    if sequence["_id"] in sequences_whitelist:
                        collapsed_isolates.append(isolate)
                        counts.collapsed_isolates += 1
                        counts.collapsed_sequences += len(isolate["sequences"])
                        break
            
            if len(collapsed_isolates) == 0:
                raise ValueError("Cannot have zero isolates in an otu")
                
            
            otu["isolates"] = collapsed_isolates
    return reference

def dedupe_sequence_ids(reference: dict):
    used_sequences = set()

    for otu in reference["otus"]:
        for isolate in otu["isolates"]:
            for sequence in isolate["sequences"]:
                sequence["_id"] = generate_sequence_id(sequence["_id"], used_sequences)
                used_sequences.add(sequence["_id"])
    return reference

def generate_sequence_id(sequence_id: str, used_sequences: set[str]):
    count = 1
    while True:
        new_sequence_id = f"{sequence_id}-{count}"
        if new_sequence_id not in used_sequences:
            break

        count += 1
    return new_sequence_id

def check_duplicates(reference: dict):
    all_seqs = []
    for otu in reference["otus"]:
        for isolate in otu["isolates"]:
            for sequence in isolate["sequences"]:
                all_seqs.append(sequence["_id"])

    item_counts = Counter(all_seqs)
    duped_sequences = {item for item, count in item_counts.items() if count > 1}
    print(f"Total seqs {len(all_seqs)} unique: {len(set(all_seqs))}")

    duped_isolates = []
    duped_otus = set()
    for otu in reference["otus"]:
        counted_otu = False
        for isolate in otu["isolates"]:
            for sequence in isolate["sequences"]:
                if sequence["_id"] in duped_sequences:
                    duped_isolates.append(isolate["id"])
                    duped_otus.add(otu["name"])
                        
                    break
    print(f"Duplicated total isolates {len(duped_isolates)} unique: {len(set(duped_isolates))}")
    print(f"Duplicated total otus {len(duped_otus)} unique: {len(set(duped_otus))}")


def parse_fasta(path: Path):
    count = 0
    headers = set()

    with open(path) as f:
        for line in f:
            if line[0] == ">":
                headers.add(line[1:].strip())
                count += 1

    if len(headers) != count:
        raise ValueError("Duplicate headers found in FASTA file")

    return headers




if __name__ == "__main__":
    main()