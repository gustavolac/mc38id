/* kcount - count occurrences of a fixed list of k-mers (k <= 32) in sequencing reads.
 *
 * Unlike `grep -oF`, overlapping matches are all counted. Unlike a general k-mer counter, only the
 * k-mers of the list are stored, so memory is a few MB and the table stays in the CPU cache.
 *
 *   kcount [-t threads] [-f auto|fastq|fasta|lines] kmers.txt [reads ...] > counts.tsv
 *
 * reads: FASTQ, FASTA or one sequence per line; plain files or "-"/nothing for stdin
 *        (compressed input: `pigz -dc x.fq.gz | kcount kmers.txt`, or pass several files).
 * output: kmer <TAB> count, for count > 0, in the order of the list.
 * The list is matched as given (strand-specific); list both strands if both are wanted.
 * stderr: one line `kcount: N sequences, M bases` so that a truncated input can be detected.
 * Exit status is non-zero on unreadable, gzip-compressed or malformed FASTQ input.
 * Build: cc -O3 -pthread -o kcount kcount.c
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <pthread.h>
#include <unistd.h>
#include <fcntl.h>

#define BLOCK (8u << 20)
enum { F_AUTO, F_FASTQ, F_FASTA, F_LINES };

static signed char code[256];
static int k, fmt = F_AUTO, nthr = 1;
static uint64_t kmask, hmask, *hkey; static int32_t *hidx; static size_t nk;

typedef struct { char *buf; size_t len; int phase; int fmt; } job_t;   /* phase: FASTQ line index mod 4 at block start */
static volatile int bad_fastq;
static job_t queue[64]; static int qh, qt, qn, done;
static pthread_mutex_t mu = PTHREAD_MUTEX_INITIALIZER;
static pthread_cond_t notempty = PTHREAD_COND_INITIALIZER, notfull = PTHREAD_COND_INITIALIZER;

static inline size_t hpos(uint64_t v) { return (size_t)((v * 0x9E3779B97F4A7C15ULL) >> 32) & hmask; }

static void scan(const char *p, const char *e, uint64_t *cnt) {   /* one sequence line */
    uint64_t v = 0; int len = 0;
    if (e > p && e[-1] == '\r') e--;
    if (e > p) { cnt[nk]++; cnt[nk + 1] += (uint64_t)(e - p); }   /* statistics: sequences, bases */
    for (; p < e; p++) {
        int c = code[(unsigned char)*p];
        if (c < 0) { len = 0; continue; }
        v = ((v << 2) | (uint64_t)c) & kmask;
        if (++len >= k) {
            size_t h = hpos(v);
            while (hidx[h] >= 0) { if (hkey[h] == v) { cnt[hidx[h]]++; break; } h = (h + 1) & hmask; }
        }
    }
}

static void process(job_t *j, uint64_t *cnt) {
    const char *p = j->buf, *end = j->buf + j->len; int ph = j->phase; const int fmt = j->fmt;
    while (p < end) {
        const char *nl = memchr(p, '\n', (size_t)(end - p)); if (!nl) nl = end;
        if (fmt == F_FASTQ) { if (ph == 0 && (nl == p || *p != '@')) bad_fastq = 1; if (ph == 1) scan(p, nl, cnt); ph = (ph + 1) & 3; }
        else if (fmt == F_FASTA) { if (*p != '>') scan(p, nl, cnt); }
        else scan(p, nl, cnt);
        p = nl + 1;
    }
}

static void *worker(void *arg) {
    uint64_t *cnt = arg;
    for (;;) {
        pthread_mutex_lock(&mu);
        while (!qn && !done) pthread_cond_wait(&notempty, &mu);
        if (!qn && done) { pthread_mutex_unlock(&mu); return NULL; }
        job_t j = queue[qh]; qh = (qh + 1) & 63; qn--;
        pthread_cond_signal(&notfull); pthread_mutex_unlock(&mu);
        process(&j, cnt); free(j.buf);
    }
}

static void submit(char *buf, size_t len, int phase, int f) {
    pthread_mutex_lock(&mu);
    while (qn == 64) pthread_cond_wait(&notfull, &mu);
    queue[qt] = (job_t){ buf, len, phase, f }; qt = (qt + 1) & 63; qn++;
    pthread_cond_signal(&notempty); pthread_mutex_unlock(&mu);
}

/* Reads one input, cutting blocks at line boundaries. Note: in FASTA a sequence wrapped over several
 * lines loses the k-mers that span a line break; reads are normally on a single line. */
static int feed(int fd, uint64_t *cnt0, int fmt) {              /* fmt is local: one input, one format */
    char *buf = malloc(BLOCK + 1); size_t have = 0; int phase = 0, first = 1; ssize_t r;
    if (!buf) return 1;
    for (;;) {
        r = read(fd, buf + have, BLOCK - have);
        if (r < 0) { perror("read"); return 1; }
        have += (size_t)r;
        if (first && have >= 2) {
            if ((unsigned char)buf[0] == 0x1f && (unsigned char)buf[1] == 0x8b) { fprintf(stderr, "kcount: input is gzip-compressed; use `gzip -dc file | kcount ...`\n"); return 1; }
            if (fmt == F_AUTO) fmt = buf[0] == '@' ? F_FASTQ : buf[0] == '>' ? F_FASTA : F_LINES;
            first = 0;
        }
        if (first && r == 0 && fmt == F_AUTO) fmt = F_LINES;
        if (r > 0 && have < BLOCK) continue;                       /* fill the block */
        size_t cut = have;
        if (r > 0) { while (cut && buf[cut - 1] != '\n') cut--; if (!cut) { fprintf(stderr, "kcount: line longer than %u bytes\n", BLOCK); return 1; } }
        if (cut) {
            char *next = malloc(BLOCK + 1); if (!next) return 1;
            memcpy(next, buf + cut, have - cut);
            int np = phase;
            if (fmt == F_FASTQ) { size_t n = 0; for (const char *q = buf; (q = memchr(q, '\n', (size_t)(buf + cut - q))); q++) n++;
                                  if (r == 0 && buf[cut - 1] != 0x0a) n++;
                                  np = (int)((phase + n) & 3); }
            if (nthr > 1) submit(buf, cut, phase, fmt); else { job_t j = { buf, cut, phase, fmt }; process(&j, cnt0); free(buf); }
            buf = next; have -= cut; phase = np;
        }
        if (r == 0) break;
    }
    free(buf); return 0;
}

int main(int argc, char **argv) {
    int o;
    while ((o = getopt(argc, argv, "t:f:")) != -1) {
        if (o == 't') nthr = atoi(optarg);
        else if (o == 'f') fmt = !strcmp(optarg, "fastq") ? F_FASTQ : !strcmp(optarg, "fasta") ? F_FASTA : !strcmp(optarg, "lines") ? F_LINES : F_AUTO;
        else { fprintf(stderr, "usage: kcount [-t threads] [-f auto|fastq|fasta|lines] kmers.txt [reads ...]\n"); return 2; }
    }
    if (optind >= argc || nthr < 1) { fprintf(stderr, "usage: kcount [-t threads] [-f auto|fastq|fasta|lines] kmers.txt [reads ...]\n"); return 2; }
    memset(code, -1, sizeof code);
    code['A'] = code['a'] = 0; code['C'] = code['c'] = 1; code['G'] = code['g'] = 2; code['T'] = code['t'] = 3;
    FILE *f = fopen(argv[optind], "r"); if (!f) { perror(argv[optind]); return 1; }
    size_t cap = 1 << 16; char (*km)[34] = malloc(cap * 34); char line[4096];
    while (fgets(line, sizeof line, f)) {
        int l = (int)strcspn(line, "\r\n\t "); if (!l) continue;
        if (!k) k = l;
        if (l != k || k > 32) { fprintf(stderr, "kcount: k-mers must share one length <= 32\n"); return 1; }
        if (nk == cap) { cap *= 2; km = realloc(km, cap * 34); }
        memcpy(km[nk], line, (size_t)l); km[nk][l] = 0; nk++;
    }
    fclose(f);
    if (!nk) { fprintf(stderr, "kcount: empty k-mer list\n"); return 1; }
    size_t hs = 1; while (hs < nk * 4) hs <<= 1;
    hmask = hs - 1; kmask = k == 32 ? ~0ULL : ((1ULL << (2 * k)) - 1);
    hkey = malloc(hs * sizeof *hkey); hidx = malloc(hs * sizeof *hidx);
    int32_t *dup = malloc(nk * sizeof *dup);                       /* a repeated k-mer reports the count of its first copy */
    for (size_t i = 0; i < hs; i++) hidx[i] = -1;
    for (size_t i = 0; i < nk; i++) {
        uint64_t v = 0; int ok = 1; dup[i] = -1;
        for (int j = 0; j < k; j++) { int c = code[(unsigned char)km[i][j]]; if (c < 0) { ok = 0; break; } v = (v << 2) | (uint64_t)c; }
        if (!ok) continue;
        size_t h = hpos(v);
        while (hidx[h] >= 0 && hkey[h] != v) h = (h + 1) & hmask;
        if (hidx[h] < 0) { hkey[h] = v; hidx[h] = (int32_t)i; dup[i] = (int32_t)i; } else dup[i] = hidx[h];
    }
    uint64_t **cnt = malloc((size_t)nthr * sizeof *cnt); pthread_t *th = malloc((size_t)nthr * sizeof *th);
    for (int t = 0; t < nthr; t++) cnt[t] = calloc(nk + 2, sizeof **cnt);   /* + sequences, bases */
    if (nthr > 1) for (int t = 0; t < nthr; t++) pthread_create(&th[t], NULL, worker, cnt[t]);
    int rc = 0;
    if (optind + 1 >= argc) rc = feed(0, cnt[0], fmt);
    else for (int i = optind + 1; i < argc && !rc; i++) {
        int fd = strcmp(argv[i], "-") ? open(argv[i], O_RDONLY) : 0;
        if (fd < 0) { perror(argv[i]); rc = 1; break; }
        rc = feed(fd, cnt[0], fmt); if (fd) close(fd);              /* -f auto: detected again for each file */
    }
    if (nthr > 1) {
        pthread_mutex_lock(&mu); done = 1; pthread_cond_broadcast(&notempty); pthread_mutex_unlock(&mu);
        for (int t = 0; t < nthr; t++) pthread_join(th[t], NULL);
        for (int t = 1; t < nthr; t++) for (size_t i = 0; i < nk + 2; i++) cnt[0][i] += cnt[t][i];
    }
    if (rc) return rc;
    if (bad_fastq) { fprintf(stderr, "kcount: malformed FASTQ (a record does not start with '@'; blank or wrapped lines?)\n"); return 1; }
    fprintf(stderr, "kcount: %llu sequences, %llu bases\n", (unsigned long long)cnt[0][nk], (unsigned long long)cnt[0][nk + 1]);
    static char obuf[1 << 16]; setvbuf(stdout, obuf, _IOFBF, sizeof obuf);
    for (size_t i = 0; i < nk; i++) if (dup[i] >= 0 && cnt[0][dup[i]]) printf("%s\t%llu\n", km[i], (unsigned long long)cnt[0][dup[i]]);
    return 0;
}
