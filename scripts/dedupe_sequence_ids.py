from pathlib import Path
import json

cluster_path = "results/clusters"
reference_path = "input/reference.json"
output_path = "deduped_reference.json"

def main():
    with open(reference_path) as ref_f:
        reference = json.load(ref_f)
   
    reference = dedupe_sequence_ids(reference)

    with open(output_path, "w") as output_f:
        json.dump(reference, output_f)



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

if __name__ == "__main__":
    main()