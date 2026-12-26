Records of forge_centre.py for classes 31, 59 and 63. See ../VERIFY22.md and ../forge_centre.txt.
tight{31,59,63}.json.gz are the prefix queues from forge_tight.py --search (400, 400 and 375 batches).
centre{k}.jsonl.gz records every later step. centre{k}.json.gz is the matching final queue snapshot.
part63-{0,1,2} hold consecutive slices of the class 63 prefix queue. Their concatenation in order is the
queue of tight63.json.gz. A directory rest-i inside a record continues the queue which that record left.
The starting queues of rest-0, rest-1, ... concatenated in order equal that leftover queue.
Every final queue is empty. The records are a proof only together with a replay from the six-bit words.
The replay does not write here. Copy the directory before running --search on it.
