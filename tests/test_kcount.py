#!/usr/bin/env python3
"""Self-test for kcount: compares with a brute-force counter on synthetic inputs (FASTQ, FASTA, lines; CRLF;
several files; 1 and 4 threads; inputs larger than one 8 MB block) and checks the error paths.
Usage: test_kcount.py <kcount binary> <work dir>"""
import sys, os, random, subprocess, collections, gzip
K, W = sys.argv[1], sys.argv[2]; random.seed(7); os.makedirs(W, exist_ok=True)
kmers = list({"".join(random.choice("ACGT") for _ in range(31)) for _ in range(400)})
open(W + "/k.txt", "w").write("\n".join(kmers) + "\n"); ks = set(kmers)
def read():
    L = random.randint(40, 160); s = [random.choice("ACGT") for _ in range(L)]
    for _ in range(random.randint(0, 3)):                      # plant panel k-mers, sometimes overlapping
        k = random.choice(kmers); i = random.randint(0, max(0, L - 31)); s[i:i + 31] = list(k)
        if random.random() < 0.3:
            k2 = random.choice(kmers); j = min(L - 31, i + random.randint(1, 20))
            if j >= 0: s[j:j + 31] = list(k2)
    if random.random() < 0.05: s[random.randint(0, L - 1)] = "N"
    if random.random() < 0.05: s = [c.lower() for c in s]
    return "".join(s)[:L]
def brute(reads):
    c = collections.Counter(); nb = 0
    for r in reads:
        u = r.upper(); nb += len(r)
        for i in range(len(u) - 30):
            if u[i:i + 31] in ks: c[u[i:i + 31]] += 1
    return c, nb
def run(args, stdin=None):
    p = subprocess.run([K] + args, stdin=stdin, capture_output=True, text=True)
    c = collections.Counter({l.split("\t")[0]: int(l.split("\t")[1]) for l in p.stdout.splitlines()})
    return p.returncode, c, p.stderr.strip()
fails = 0
def check(name, got, exp, nseq, nb):
    global fails
    rc, c, err = got; ok = rc == 0 and c == exp and err == "kcount: %d sequences, %d bases" % (nseq, nb)
    print("%-52s %s" % (name, "ok" if ok else "FAIL rc=%d diff=%d stderr=%s" % (rc, len(set(c.items()) ^ set(exp.items())), err))); fails += not ok
N = 90000                                                      # ~9-27 MB per file: more than one block
A = [read() for _ in range(N)]; B = [read() for _ in range(N // 3)]
qual = lambda r: "".join(random.choice("@ACGT+I#") for _ in r)   # quality lines that look like headers or bases
def fq(reads, nl="\n"): return "".join("@r%d%s%s%s+%s%s%s" % (i, nl, r, nl, nl, qual(r), nl) for i, r in enumerate(reads))
open(W + "/a.fq", "w", newline="").write(fq(A)); open(W + "/b.fq", "w", newline="").write(fq(B))
open(W + "/a.crlf.fq", "w", newline="").write(fq(B, "\r\n"))
open(W + "/a.fa", "w").write("".join(">r%d\n%s\n" % (i, r) for i, r in enumerate(A)))
open(W + "/a.txt", "w").write("\n".join(A))                    # no trailing newline
ea, na = brute(A); eb, nb = brute(B); eab = ea + eb
for t in ("1", "4"):
    check("fastq file -t " + t, run(["-t", t, W + "/k.txt", W + "/a.fq"]), ea, len(A), na)
    check("fastq stdin -t " + t, run(["-t", t, W + "/k.txt"], open(W + "/a.fq")), ea, len(A), na)
    check("fasta file -t " + t, run(["-t", t, W + "/k.txt", W + "/a.fa"]), ea, len(A), na)
    check("lines, no final newline -t " + t, run(["-t", t, W + "/k.txt", W + "/a.txt"]), ea, len(A), na)
    check("fastq CRLF -t " + t, run(["-t", t, W + "/k.txt", W + "/a.crlf.fq"]), eb, len(B), nb)
    check("two fastq files -t " + t, run(["-t", t, W + "/k.txt", W + "/a.fq", W + "/b.fq"]), eab, len(A) + len(B), na + nb)
    check("mixed formats (fasta + fastq + lines) -t " + t, run(["-t", t, W + "/k.txt", W + "/a.fa", W + "/b.fq", W + "/a.txt"]), ea + eb + ea, 2 * len(A) + len(B), 2 * na + nb)
with gzip.open(W + "/b.fq.gz", "wt") as f: f.write(fq(B))
rc, c, err = run([W + "/k.txt", W + "/b.fq.gz"]); ok = rc != 0 and "gzip" in err; print("%-52s %s" % ("gzip argument is refused", "ok" if ok else "FAIL")); fails += not ok
open(W + "/bad.fq", "w").write(fq(B[:10]) + "\n" + fq(B[10:20]))
rc, c, err = run([W + "/k.txt", W + "/bad.fq"]); ok = rc != 0 and "malformed" in err; print("%-52s %s" % ("blank line inside FASTQ is refused", "ok" if ok else "FAIL")); fails += not ok
rc, c, err = run([W + "/k.txt"], open(os.devnull)); ok = rc == 0 and not c and "0 sequences, 0 bases" in err; print("%-52s %s" % ("empty input reports 0 bases", "ok" if ok else "FAIL")); fails += not ok
print("FAILURES:", fails); sys.exit(1 if fails else 0)
