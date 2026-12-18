// investigations/architecture/code/parse.c
// Parse inspected unisex seven-column pairs. Preserve diagonal counts for QC.
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>

static int integer(const char **p) {
    const char *s=*p;
    int x=0;
    if (*s<'0'||*s>'9') return -1;
    while (*s>='0' && *s<='9') {
        if (x>30000000) return -1;
        x=10*x+*(s++)-'0';
    }
    *p=s;
    return x;
}
static int chrnum(const char **p) {
    if (strncmp(*p,"chr",3)) return -1;
    (*p)+=3;
    if (**p=='X'||**p=='Y') return *(*p)++-'X'+19;
    return integer(p)-1;
}
int count(const char *s, int n, int *off, int *len, const double *cpg,
          int *counts, double *sums, int *tot, uint32_t *packed) {
    const char *end=s+n;
    while (s<end) {
        if (end-s<18 || *s++!='.' || *s++!='\t') return 1;
        int a=chrnum(&s);
        if(a<0||a>20||*s++!='\t') return 2;
        int x=integer(&s);
        if(x<0||x>len[a]||*s++!='\t') return 3;
        int b=chrnum(&s);
        if(b<0||b>20||*s++!='\t') return 4;
        int y=integer(&s);
        if(y<0||y>len[b]||end-s<5||*s!='\t'||s[2]!='\t'||s[4]!='\n') return 5;
        s+=5;
        tot[0]++;
        if(a==b){
            tot[1]++;
            if(a<19) {
                tot[2]++;
                if(abs(y-x)>=10000) tot[3]++;
                if(abs(y-x)>=10000000) tot[4]++;
            }
        }
        int i=off[a]+(x+500000)/1000000,j=off[b]+(y+500000)/1000000;
        if(i>=off[a+1]||j>=off[b+1]) return 6;
        int h=i>j?i:j,l=i>j?j:i;
        packed[h*(h+1)/2+l]++;
        if(i==j) continue;
        if(isfinite(cpg[j])) {counts[i]++; sums[i]+=cpg[j];}
        if(isfinite(cpg[i])) {counts[j]++; sums[j]+=cpg[i];}
    }
    return 0;
}
