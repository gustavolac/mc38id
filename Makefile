CC ?= cc
kcount: kcount.c
	$(CC) -O3 -pthread -o kcount kcount.c
# classifier on six bundled per-site tables, the low-depth mode on seven subsampled tables, then the counter against a brute-force reference
test: kcount
	python3 mc38id.py --panel panel --sites test/*.sites.tsv | cut -f1,2 > test/observed.tsv
	diff test/expected.tsv test/observed.tsv && echo "mc38id: OK"
	python3 mc38id.py --panel panel --sites --low-depth test/low_depth/*.sites.tsv | cut -f1,2 > test/low_depth/observed.tsv
	diff test/low_depth/expected.tsv test/low_depth/observed.tsv && echo "mc38id --low-depth: OK"
	python3 tests/test_kcount.py ./kcount /tmp/kcount-selftest && echo "kcount: OK"
clean:
	rm -f kcount test/observed.tsv test/low_depth/observed.tsv
.PHONY: test clean
