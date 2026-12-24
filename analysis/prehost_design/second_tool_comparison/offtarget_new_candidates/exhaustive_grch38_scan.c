/* Exhaustive ungapped GRCh38 scan for 20-nt spacers, <=3 mismatches, NGG/NAG PAM, both strands.
 * Coordinates follow build_editing_offtarget.py: pos_1based = 1-based start of the protospacer on the plus strand.
 * Build: gcc -O3 -march=native -pthread -o exhaustive_grch38_scan exhaustive_grch38_scan.c
 * Usage: ./exhaustive_grch38_scan FASTA spacers.txt out.tsv   (spacers.txt: one 20-nt spacer per line) */
#define _GNU_SOURCE
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <ctype.h>
#include <pthread.h>

#define MAXSP 64
static char *genome; static long glen;
static char names[512][128]; static long starts[512], ends[512]; static int nchr;
static char sp[MAXSP][21]; static int nsp;
static uint64_t enc_sp[MAXSP];
static uint64_t enc_rc[MAXSP];
static uint8_t lut[256];

static int code(char c){ switch(toupper((unsigned char)c)){case 'A':return 0;case 'C':return 1;case 'G':return 2;case 'T':return 3;} return 4; }
static uint64_t enc20(const char *s){ uint64_t v=0; for(int k=0;k<20;k++) v |= (uint64_t)code(s[k]) << (2*(19-k)); return v; }
static void rc(const char *s, char *o){ for(int k=0;k<20;k++){ char c=s[19-k]; o[k]= c=='A'?'T':c=='C'?'G':c=='G'?'C':c=='T'?'A':'N'; } o[20]=0; }

typedef struct { int chr; char *buf; size_t len; } Job;
static inline int mmcount(uint64_t x){ x = (x | (x>>1)) & 0x5555555555ULL; return __builtin_popcountll(x); }

static void *worker(void *arg){
    Job *J = (Job*)arg; int ci=J->chr; long s=starts[ci], e=ends[ci]; long n=e-s;
    uint8_t *a = malloc(n+1);
    for(long i=0;i<n;i++) a[i]=lut[(unsigned char)genome[s+i]];
    FILE *f = open_memstream(&J->buf, &J->len);
    uint64_t fwd=0, bad=0;
    for(long i=0;i<n;i++){
        uint8_t b=a[i];
        fwd = (fwd<<2) | (uint64_t)(b<4?b:0);
        bad = (bad<<1) | (uint64_t)(b>=4);
        if(i>=22){
            uint64_t win23 = bad & ((1ULL<<23)-1);
            /* plus strand: protospacer [i-22..i-3], PAM [i-2..i]; pam[1]=a[i-1], pam[2]=a[i] */
            int p1=a[i-1], p2=a[i];
            int ngg = (p1==2 && p2==2), nag=(p1==0 && p2==2);
            if((ngg||nag) && win23==0){
                uint64_t w = (fwd >> 6) & 0xFFFFFFFFFFULL;
                long p0 = i-22;
                for(int q=0;q<nsp;q++){
                    uint64_t x = w ^ enc_sp[q];
                    int mm = mmcount(x);
                    if(mm<=3){
                        int seed=0; for(int k=8;k<20;k++) if(((x>>(2*(19-k)))&3)) seed++;
                        fprintf(f, "%s\t%s\t%ld\t+\t%d\t%d\t%s\n", sp[q], names[ci], p0+1, mm, seed, ngg?"NGG":"NAG");
                    }
                }
            }
            /* minus strand: plus window [i-19..i]; PAM plus [i-22..i-20]; revcomp(PAM)=NGG iff a[i-22]==C && a[i-21]==C; NAG iff C,T */
            int q0=a[i-22], q1=a[i-21];
            int mngg=(q0==1&&q1==1), mnag=(q0==1&&q1==3);
            if((mngg||mnag) && win23==0){
                uint64_t w = fwd & 0xFFFFFFFFFFULL;
                long ws = i-19;
                for(int q=0;q<nsp;q++){
                    uint64_t x = w ^ enc_rc[q];
                    int mm = mmcount(x);
                    if(mm<=3){
                        int seed=0; for(int p=8;p<20;p++){ int k=19-p; if(((x>>(2*(19-k)))&3)) seed++; }
                        fprintf(f, "%s\t%s\t%ld\t-\t%d\t%d\t%s\n", sp[q], names[ci], ws+1, mm, seed, mngg?"NGG":"NAG");
                    }
                }
            }
        }
    }
    fclose(f); free(a); return NULL;
}

int main(int argc, char **argv){
    if(argc<4){ fprintf(stderr,"usage: %s fasta spacers out\n", argv[0]); return 1; }
    FILE *fp=fopen(argv[1],"rb"); if(!fp){perror("fasta");return 1;}
    fseek(fp,0,SEEK_END); long fsz=ftell(fp); fseek(fp,0,SEEK_SET);
    char *raw=malloc(fsz+1); if(fread(raw,1,fsz,fp)!=(size_t)fsz){perror("read");return 1;} fclose(fp);
    genome=malloc(fsz+1); glen=0; nchr=0; long cur=-1;
    for(long i=0;i<fsz;){
        if(raw[i]=='>'){
            if(cur>=0) ends[cur]=glen;
            long j=i+1; int k=0; while(j<fsz && raw[j]!=' ' && raw[j]!='\t' && raw[j]!='\n' && raw[j]!='\r'){ if(k<127) names[nchr][k++]=raw[j]; j++; }
            names[nchr][k]=0; while(j<fsz && raw[j]!='\n') j++;
            cur=nchr++; starts[cur]=glen; i=j+1; continue;
        }
        long j=i; while(j<fsz && raw[j]!='\n' && raw[j]!='>') genome[glen++]=raw[j++];
        i = (j<fsz && raw[j]=='\n')? j+1 : j;
    }
    if(cur>=0) ends[cur]=glen;
    free(raw);
    for(int i=0;i<256;i++) lut[i]=code((char)i);
    FILE *sf=fopen(argv[2],"r"); char line[256];
    while(fgets(line,sizeof line,sf)){ line[strcspn(line,"\r\n")]=0; if(strlen(line)<20) continue; strncpy(sp[nsp],line,20); sp[nsp][20]=0;
        for(int k=0;k<20;k++) sp[nsp][k]=toupper((unsigned char)sp[nsp][k]);
        enc_sp[nsp]=enc20(sp[nsp]); char r[21]; rc(sp[nsp],r); enc_rc[nsp]=enc20(r); nsp++; }
    fclose(sf);
    fprintf(stderr,"sequences=%d bases=%ld spacers=%d\n", nchr, glen, nsp);
    Job jobs[512]; pthread_t th[512];
    int nthr = 8;
    for(int b=0;b<nchr;b+=nthr){
        int e2 = b+nthr<nchr? b+nthr : nchr;
        for(int c=b;c<e2;c++){ jobs[c].chr=c; jobs[c].buf=NULL; jobs[c].len=0; pthread_create(&th[c],NULL,worker,&jobs[c]); }
        for(int c=b;c<e2;c++) pthread_join(th[c],NULL);
    }
    FILE *o=fopen(argv[3],"w");
    fprintf(o,"spacer\tchrom\tpos_1based\tstrand\tmm_total\tmm_seed_12nt\tpam_class\n");
    for(int c=0;c<nchr;c++) if(jobs[c].len) fwrite(jobs[c].buf,1,jobs[c].len,o);
    fclose(o);
    return 0;
}
