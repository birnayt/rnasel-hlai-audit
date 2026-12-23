#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static char cod[64];
static int bmap[256];

void init_cod(void) {
    memset(bmap, -1, sizeof(bmap));
    bmap[(int)'T'] = bmap[(int)'t'] = 0;
    bmap[(int)'C'] = bmap[(int)'c'] = 1;
    bmap[(int)'A'] = bmap[(int)'a'] = 2;
    bmap[(int)'G'] = bmap[(int)'g'] = 3;
    const char *tbl = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRLLLLMTTTNNKKSSRRVVVVAAAADDEEGGGG";
    memcpy(cod, tbl, 64);
}

static char hdr[1024];
static char seq[2000000];
static char rev[2000000];
static char aa[700000];

void check_pat(const char *h, const char *strand, int fr, int m, const char *pat, const char *tag) {
    char *p = strstr(aa, pat);
    while (p) {
        int pos = (int)(p - aa);
        int plen = (int)strlen(pat);
        int st = pos > 5 ? pos - 5 : 0;
        int en = pos + plen + 10 < m ? pos + plen + 10 : m;
        char ctx[64]; int k = en - st; if (k > 63) k = 63; memcpy(ctx, aa + st, k); ctx[k] = 0;
        printf("%s [%s] %s (%s fr%d pos=%d): %s\n", tag, pat, h, strand, fr, pos, ctx);
        p = strstr(p + 1, pat);
    }
}

void scan_seq(const char *h, const char *s, int n, const char *strand) {
    for (int fr = 0; fr < 3; fr++) {
        int m = 0;
        for (int i = fr; i + 2 < n; i += 3) {
            int a = bmap[(unsigned char)s[i]];
            int b = bmap[(unsigned char)s[i+1]];
            int c = bmap[(unsigned char)s[i+2]];
            aa[m++] = (a < 0 || b < 0 || c < 0) ? 'X' : cod[a*16 + b*4 + c];
        }
        aa[m] = 0;
        check_pat(h, strand, fr, m, "KLHVLKLK", "HIT8");
        check_pat(h, strand, fr, m, "KLHVLKLKK", "HIT9");
        check_pat(h, strand, fr, m, "KLHVLKL", "HIT7");
        check_pat(h, strand, fr, m, "RQEPPPAA", "HIT_RQ");
        check_pat(h, strand, fr, m, "NELVRTKT", "HIT_NE");
        check_pat(h, strand, fr, m, "DELVRTKT", "HIT_DE");
    }
}

void process(const char *s, int n) {
    if (n < 24) return;
    scan_seq(hdr, s, n, "+");
    static const char rc_tbl[4] = {'A','G','T','C'};
    for (int i = 0; i < n; i++) {
        int b = bmap[(unsigned char)s[n-1-i]];
        rev[i] = (b < 0) ? 'N' : rc_tbl[b];
    }
    rev[n] = 0;
    scan_seq(hdr, rev, n, "-");
}

int main(void) {
    init_cod();
    char line[65536];
    int n = 0, recs = 0;
    hdr[0] = 0;
    while (fgets(line, sizeof(line), stdin)) {
        if (line[0] == '>') {
            if (n > 0) process(seq, n);
            n = 0; recs++;
            strncpy(hdr, line + 1, 180);
            hdr[180] = 0;
            char *sp = strpbrk(hdr, " \t\r\n");
            if (sp) *sp = 0;
        } else {
            int l = (int)strlen(line);
            while (l > 0 && (line[l-1] == '\n' || line[l-1] == '\r')) l--;
            if (n + l < 1999990) { memcpy(seq + n, line, l); n += l; }
        }
    }
    if (n > 0) process(seq, n);
    fprintf(stderr, "Scanned %d transcripts\n", recs);
    return 0;
}
