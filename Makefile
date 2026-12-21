CC ?= cc
kcount: kcount.c
	$(CC) -O3 -pthread -o kcount kcount.c
test: kcount
	python3 mc38id.py --panel panel --sites test/*.sites.tsv | cut -f1,2 > test/observed.tsv
	diff test/expected.tsv test/observed.tsv && echo "mc38id: OK"
	printf 'CTCTTGCCTACGCCATCAGCTCCAACCATCA\n' | ./kcount panel/kmers.txt | grep -q CTCTTGCCTACGCCATCAGCTCCAACCATCA && echo "kcount: OK"
clean:
	rm -f kcount test/observed.tsv
.PHONY: test clean
