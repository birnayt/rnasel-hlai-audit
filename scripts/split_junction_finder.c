/*
 * Exact fast split-read deletion junction finder for RNase L UU/UA motif analysis.
 * Mirrors Anthropic Conjecture #26 method:
 *   - 1-per-gene MANE Select / GENCODE v44 coding transcripts
 *   - Deletion length 4..400 nt
 *   - >=14 nt flanks on each side, <=1 mismatch per flank
 *   - Colinear read counting per transcript for RPM normalization
 *   - Full microhomology interval [mh_min, mh_max] checked for UU/UA (TT/TA in DNA)
 *   - Separate tracking of BOTH_UU_UA, ONE_UG, OTHER_MIXED, CONTROL_NONRNL
 *   - Reads gzipped FASTQ from stdin (e.g., gunzip -c run.fastq.gz | ./split_junction_finder ...)
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

#define KMER_K 16
#define KMER_MASK ((1ULL << (2 * KMER_K)) - 1ULL)
#define HASH_BITS 27
#define HASH_SIZE (1ULL << HASH_BITS)
#define HASH_MASK (HASH_SIZE - 1ULL)
#define EMPTY_KEY 0xFFFFFFFFFFFFFFFFULL
#define AMBIG_VAL 0xFFFFFFFFU
#define MAX_TX 32768
#define MAX_DEL 400
#define MIN_DEL 4
#define MIN_FLANK 14
#define MAX_MM_FLANK 1

typedef struct {
    uint64_t key; /* 32-bit kmer packed in low 32 bits, or EMPTY_KEY */
    uint32_t val; /* (tx_idx << 17) | pos, or AMBIG_VAL */
} HashSlot;

typedef struct {
    char *tx_id;
    char *gene;
    int cds_s0;
    int cds_e0;
    int len;
    char *seq;
    uint64_t colinear;
} Transcript;

typedef struct JuncEntry {
    uint32_t tx_idx;
    uint32_t cut1;
    uint32_t cut2;
    uint16_t mh_len;
    uint8_t motif_cls; /* 1=BOTH_UU_UA, 2=ONE_UG, 3=CONTROL_NONRNL, 4=OTHER */
    uint8_t in_cds;
    char d1[3];
    char d2[3];
    uint32_t n_fwd;
    uint32_t n_rev;
    struct JuncEntry *next;
} JuncEntry;

#define JH_SIZE (1U << 21)
#define JH_MASK (JH_SIZE - 1U)
static JuncEntry *jtable[JH_SIZE];

static HashSlot *khash = NULL;
static Transcript txs[MAX_TX];
static int n_tx = 0;

static inline int nt2b(char c) {
    switch (c) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': case 'U': case 'u': return 3;
        default: return -1;
    }
}

static inline char comp_b(char c) {
    switch (c) {
        case 'A': return 'T';
        case 'T': return 'A';
        case 'C': return 'G';
        case 'G': return 'C';
        default: return 'N';
    }
}

static inline uint64_t mix64(uint64_t x) {
    x ^= x >> 30; x *= 0xbf58476d1ce4e5b9ULL;
    x ^= x >> 27; x *= 0x94d049bb133111ebULL;
    x ^= x >> 31; return x;
}

static void khash_insert(uint64_t kmer, uint32_t val) {
    uint64_t h = mix64(kmer) & HASH_MASK;
    while (1) {
        if (khash[h].key == EMPTY_KEY) {
            khash[h].key = kmer;
            khash[h].val = val;
            return;
        }
        if (khash[h].key == kmer) {
            khash[h].val = AMBIG_VAL;
            return;
        }
        h = (h + 1) & HASH_MASK;
    }
}

static inline uint32_t khash_get(uint64_t kmer) {
    uint64_t h = mix64(kmer) & HASH_MASK;
    while (1) {
        uint64_t k = khash[h].key;
        if (k == EMPTY_KEY) return AMBIG_VAL;
        if (k == kmer) return khash[h].val;
        h = (h + 1) & HASH_MASK;
    }
}

static int is_uu_ua(char a, char b) {
    return (a == 'T' && (b == 'T' || b == 'A'));
}

static int is_ug(char a, char b) {
    return (a == 'T' && b == 'G');
}

static void record_junction(uint32_t tx_idx, uint32_t cut1, uint32_t cut2, int is_rev) {
    Transcript *t = &txs[tx_idx];
    if (cut1 < 2 || cut2 < 2 || cut2 >= (uint32_t)t->len) return;
    /* Canonical left-shift across microhomology */
    uint32_t l1 = cut1, l2 = cut2;
    while (l1 > 2 && l2 > 2 && t->seq[l1 - 1] == t->seq[l2 - 1]) { l1--; l2--; }
    uint32_t r1 = cut1, r2 = cut2;
    while (r1 < (uint32_t)t->len - 1 && r2 < (uint32_t)t->len - 1 && t->seq[r1] == t->seq[r2]) { r1++; r2++; }
    int mh = (int)(r1 - l1);

    /* Hash by left-aligned (tx_idx, l1, l2) */
    uint64_t hk = mix64(((uint64_t)tx_idx << 36) ^ ((uint64_t)l1 << 18) ^ l2) & JH_MASK;
    for (JuncEntry *e = jtable[hk]; e; e = e->next) {
        if (e->tx_idx == tx_idx && e->cut1 == l1 && e->cut2 == l2) {
            if (is_rev) e->n_rev++; else e->n_fwd++;
            return;
        }
    }

    /* Classify motif across ALL equivalent microhomology offsets [0..mh] */
    int found_both = 0, found_ug = 0, any_rnl_or_ug = 0;
    int best_h = 0;
    for (int h = 0; h <= mh; h++) {
        uint32_t c1 = l1 + h, c2 = l2 + h;
        if (c1 < 2 || c2 < 2) continue;
        char a1 = t->seq[c1 - 2], b1 = t->seq[c1 - 1];
        char a2 = t->seq[c2 - 2], b2 = t->seq[c2 - 1];
        int u1 = is_uu_ua(a1, b1), u2 = is_uu_ua(a2, b2);
        int g1 = is_ug(a1, b1), g2 = is_ug(a2, b2);
        if (u1 && u2) { found_both = 1; best_h = h; break; }
        if ((u1 && g2) || (g1 && u2)) { found_ug = 1; best_h = h; }
        if (u1 || u2 || g1 || g2) any_rnl_or_ug = 1;
    }
    uint8_t mcls = 4;
    if (found_both) mcls = 1;
    else if (found_ug) mcls = 2;
    else if (!any_rnl_or_ug) mcls = 3;

    uint32_t bc1 = l1 + best_h, bc2 = l2 + best_h;
    JuncEntry *ne = (JuncEntry *)calloc(1, sizeof(JuncEntry));
    ne->tx_idx = tx_idx;
    ne->cut1 = l1;
    ne->cut2 = l2;
    ne->mh_len = (uint16_t)(mh > 65535 ? 65535 : mh);
    ne->motif_cls = mcls;
    ne->in_cds = (bc1 >= (uint32_t)t->cds_s0 && bc2 <= (uint32_t)t->cds_e0) ? 1 : 0;
    ne->d1[0] = t->seq[bc1 - 2]; ne->d1[1] = t->seq[bc1 - 1]; ne->d1[2] = '\0';
    ne->d2[0] = t->seq[bc2 - 2]; ne->d2[1] = t->seq[bc2 - 1]; ne->d2[2] = '\0';
    if (is_rev) ne->n_rev = 1; else ne->n_fwd = 1;
    ne->next = jtable[hk];
    jtable[hk] = ne;
}

static inline int pack_kmer(const char *s, int pos, uint64_t *out) {
    uint64_t k = 0;
    for (int i = 0; i < KMER_K; i++) {
        int b = nt2b(s[pos + i]);
        if (b < 0) return 0;
        k = (k << 2) | (uint64_t)b;
    }
    *out = k;
    return 1;
}

static void check_read(const char *read, int rlen, int is_rev, uint64_t *n_colin, uint64_t *n_junc) {
    if (rlen < 2 * MIN_FLANK + 2 || rlen > 512) return;
    /* Probe offsets 0 and 2 from each end to tolerate 1-2 bp terminal errors */
    const int offs[2] = {0, 2};
    uint32_t hitL = AMBIG_VAL, hitR = AMBIG_VAL;
    int offL = 0, offR = 0;
    for (int i = 0; i < 2 && hitL == AMBIG_VAL; i++) {
        uint64_t kl;
        if (pack_kmer(read, offs[i], &kl)) {
            uint32_t v = khash_get(kl);
            if (v != AMBIG_VAL) { hitL = v; offL = offs[i]; }
        }
    }
    for (int i = 0; i < 2 && hitR == AMBIG_VAL; i++) {
        uint64_t kr;
        int p = rlen - KMER_K - offs[i];
        if (p >= 0 && pack_kmer(read, p, &kr)) {
            uint32_t v = khash_get(kr);
            if (v != AMBIG_VAL) { hitR = v; offR = offs[i]; }
        }
    }
    if (hitL == AMBIG_VAL || hitR == AMBIG_VAL) return;
    uint32_t txL = hitL >> 17, posL = hitL & 0x1FFFFU;
    uint32_t txR = hitR >> 17, posR = hitR & 0x1FFFFU;
    if (txL != txR) return;

    int start_est = (int)posL - offL;
    int end_est = (int)posR + KMER_K + offR; /* expected end if colinear */
    int del_len = (end_est - start_est) - rlen;
    Transcript *t = &txs[txL];

    if (del_len == 0) {
        if (start_est >= 0 && start_est + rlen <= t->len) {
            int mm = 0;
            for (int i = 0; i < rlen && mm <= 2; i++)
                if (read[i] != t->seq[start_est + i]) mm++;
            if (mm <= 2) { t->colinear++; (*n_colin)++; }
        }
        return;
    }
    if (del_len < MIN_DEL || del_len > MAX_DEL) return;
    if (start_est < 0 || start_est + rlen + del_len > t->len) return;

    /* Quick rejection: check if colinear from left or right matches <= 2 mm */
    int mm_c = 0;
    if (start_est + rlen <= t->len) {
        for (int i = 0; i < rlen && mm_c <= 2; i++)
            if (read[i] != t->seq[start_est + i]) mm_c++;
        if (mm_c <= 2) return;
    }

    /* Prefix & suffix mismatch arrays for O(rlen) exact split optimization */
    int pref[514], suff[514];
    pref[0] = 0;
    for (int i = 0; i < rlen; i++)
        pref[i + 1] = pref[i] + (read[i] != t->seq[start_est + i]);
    suff[rlen] = 0;
    for (int i = rlen - 1; i >= 0; i--)
        suff[i] = suff[i + 1] + (read[i] != t->seq[start_est + del_len + i]);

    int best_s = -1, best_mm = 999;
    for (int s = MIN_FLANK; s <= rlen - MIN_FLANK; s++) {
        int mL = pref[s];
        int mR = suff[s];
        if (mL <= MAX_MM_FLANK && mR <= MAX_MM_FLANK) {
            int tot = mL + mR;
            if (tot < best_mm) { best_mm = tot; best_s = s; }
        }
    }
    if (best_s < 0) return;

    uint32_t cut1 = (uint32_t)(start_est + best_s);
    uint32_t cut2 = cut1 + (uint32_t)del_len;
    record_junction(txL, cut1, cut2, is_rev);
    (*n_junc)++;
}

int main(int argc, char **argv) {
    if (argc < 3) {
        fprintf(stderr, "Usage: gunzip -c reads.fastq.gz | %s <mane_v44_cds.tsv> <out_junctions.tsv> [out_tx_counts.tsv]\n", argv[0]);
        return 1;
    }
    const char *mane_path = argv[1];
    const char *out_junc = argv[2];
    const char *out_tx = argc >= 4 ? argv[3] : NULL;

    khash = (HashSlot *)malloc(HASH_SIZE * sizeof(HashSlot));
    if (!khash) { fprintf(stderr, "OOM allocating hash\n"); return 1; }
    for (uint64_t i = 0; i < HASH_SIZE; i++) khash[i].key = EMPTY_KEY;

    FILE *fm = fopen(mane_path, "r");
    if (!fm) { perror(mane_path); return 1; }
    size_t cap = 262144;
    char *line = (char *)malloc(cap);
    uint64_t indexed = 0;
    while (getline(&line, &cap, fm) > 0) {
        if (n_tx >= MAX_TX) break;
        char *p1 = strchr(line, '\t'); if (!p1) continue; *p1++ = 0;
        char *p2 = strchr(p1, '\t'); if (!p2) continue; *p2++ = 0;
        char *p3 = strchr(p2, '\t'); if (!p3) continue; *p3++ = 0;
        char *p4 = strchr(p3, '\t'); if (!p4) continue; *p4++ = 0;
        size_t slen = strlen(p4);
        while (slen > 0 && (p4[slen - 1] == '\n' || p4[slen - 1] == '\r')) p4[--slen] = 0;
        if (slen >= 0x1FFF0 || slen < KMER_K + 2) continue;
        Transcript *t = &txs[n_tx];
        t->tx_id = strdup(line);
        t->gene = strdup(p1);
        t->cds_s0 = atoi(p2);
        t->cds_e0 = atoi(p3);
        t->len = (int)slen;
        t->seq = strdup(p4);
        t->colinear = 0;
        uint64_t k = 0;
        int run = 0;
        for (int i = 0; i < t->len; i++) {
            int b = nt2b(t->seq[i]);
            if (b < 0) { run = 0; k = 0; continue; }
            k = ((k << 2) | (uint64_t)b) & KMER_MASK;
            run++;
            if (run >= KMER_K) {
                uint32_t pos = (uint32_t)(i - KMER_K + 1);
                khash_insert(k, ((uint32_t)n_tx << 17) | pos);
                indexed++;
            }
        }
        n_tx++;
    }
    fclose(fm);
    fprintf(stderr, "Indexed %d transcripts (%llu k-mers)\n", n_tx, (unsigned long long)indexed);

    char *hdr = (char *)malloc(4096);
    char *seq = (char *)malloc(4096);
    char *plus = (char *)malloc(4096);
    char *qual = (char *)malloc(4096);
    char rc[514];
    size_t lcap = 4096;
    uint64_t n_reads = 0, n_colin = 0, n_junc = 0;
    while (getline(&hdr, &lcap, stdin) > 0) {
        if (getline(&seq, &lcap, stdin) <= 0) break;
        if (getline(&plus, &lcap, stdin) <= 0) break;
        if (getline(&qual, &lcap, stdin) <= 0) break;
        int rlen = (int)strlen(seq);
        while (rlen > 0 && (seq[rlen - 1] == '\n' || seq[rlen - 1] == '\r')) seq[--rlen] = 0;
        n_reads++;
        uint64_t c0 = n_colin, j0 = n_junc;
        check_read(seq, rlen, 0, &n_colin, &n_junc);
        if (n_colin == c0 && n_junc == j0 && rlen <= 512) {
            for (int i = 0; i < rlen; i++) rc[i] = comp_b(seq[rlen - 1 - i]);
            rc[rlen] = 0;
            check_read(rc, rlen, 1, &n_colin, &n_junc);
        }
        if ((n_reads % 5000000ULL) == 0) {
            fprintf(stderr, "  processed %lluM reads | colinear=%llu | junc_reads=%llu\n",
                    (unsigned long long)(n_reads / 1000000ULL),
                    (unsigned long long)n_colin, (unsigned long long)n_junc);
        }
    }
    fprintf(stderr, "DONE reads=%llu colinear=%llu junc_reads=%llu\n",
            (unsigned long long)n_reads, (unsigned long long)n_colin, (unsigned long long)n_junc);

    FILE *fo = fopen(out_junc, "w");
    fprintf(fo, "tx_id\tgene\tcut1\tcut2\tdel_len\tmh_len\tmotif_cls\td1\td2\tin_cds\tn_reads\tn_fwd\tn_rev\ttx_colinear\n");
    const char *mnames[5] = {"?", "BOTH_UU_UA", "ONE_UG", "CONTROL_NONRNL", "OTHER"};
    uint64_t n_distinct = 0;
    for (uint32_t h = 0; h < JH_SIZE; h++) {
        for (JuncEntry *e = jtable[h]; e; e = e->next) {
            Transcript *t = &txs[e->tx_idx];
            fprintf(fo, "%s\t%s\t%u\t%u\t%u\t%u\t%s\t%s\t%s\t%u\t%u\t%u\t%u\t%llu\n",
                    t->tx_id, t->gene, e->cut1, e->cut2, e->cut2 - e->cut1, e->mh_len,
                    mnames[e->motif_cls], e->d1, e->d2, e->in_cds,
                    e->n_fwd + e->n_rev, e->n_fwd, e->n_rev, (unsigned long long)t->colinear);
            n_distinct++;
        }
    }
    fclose(fo);
    fprintf(stderr, "Wrote %llu distinct junctions to %s\n", (unsigned long long)n_distinct, out_junc);

    if (out_tx) {
        FILE *ftx = fopen(out_tx, "w");
        fprintf(ftx, "tx_id\tgene\tlen\tcolinear_reads\n");
        for (int i = 0; i < n_tx; i++) {
            fprintf(ftx, "%s\t%s\t%d\t%llu\n", txs[i].tx_id, txs[i].gene, txs[i].len, (unsigned long long)txs[i].colinear);
        }
        fclose(ftx);
    }
    return 0;
}
