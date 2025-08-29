from pathlib import Path
import json
import sys
from types import SimpleNamespace

reference_path = sys.argv[1]

class ReferenceCounts(SimpleNamespace):
    reference_isolates_counts = []
    reference_sequences_counts = []


def main():
    counts = ReferenceCounts()

    with open(reference_path) as ref_f:
        reference = json.load(ref_f)

    get_reference_stats(reference, counts)



    print(f"Total reference isolates: {sum(counts.reference_isolates_counts)}")
    print(f"Top 10 reference isolates: {counts.reference_isolates_counts[0:10]}")

def get_reference_stats(reference: dict, counts: ReferenceCounts):
    for otu in reference["otus"]:
        isolates = otu["isolates"]
        counts.reference_isolates_counts.append(len(isolates))

        if len(isolates) > 1000:
            print(otu["_id"], len(isolates))

        sequence_counts = 0
        for isolate in isolates:
            sequence_counts += len(isolate["sequences"])
        counts.reference_sequences_counts.append(sequence_counts)

    counts.reference_isolates_counts.sort(reverse=True)
    counts.reference_sequences_counts.sort(reverse=True)





if __name__ == "__main__":
    main()