#include <stdio.h>
#include <stdlib.h>
#include <string.h>
static char cod[64]; static int bmap[256];
void init_cod(void){
  memset(bmap,-1,sizeof(bmap));
  bmap[(int)'T']=bmap[(int)'t']=0; bmap[(int)'C']=bmap[(int)'c']=1;
  bmap[(int)'A']=bmap[(int)'a']=2; bmap[(int)'G']=bmap[(int)'g']=3;
  memcpy(cod,"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRLLLLMTTTNNKKSSRRVVVVAAAADDEEGGGG",64);
}
static char hdr[1024], seq[2000000], rev[2000000], aa[700000];
static const char *PATS[] = {"KLKHVLLKK","KKLHVLLKK","KLKHVLKLK","KKLHVLKLK","KLHKVLLKK","KLKHVLLK","KKLHVLLK","KLKHVLKL","QREPPPAA","RQEPPAPA","QREPPAPA",NULL};
void scan_seq(const char *h, const char *s, int n, const char *st){
  for(int fr=0;fr<3;fr++){
    int m=0;
    for(int i=fr;i+2<n;i+=3){
      int a=bmap[(unsigned char)s[i]], b=bmap[(unsigned char)s[i+1]], c=bmap[(unsigned char)s[i+2]];
      aa[m++]=(a<0||b<0||c<0)?'X':cod[a*16+b*4+c];
    }
    aa[m]=0;
    for(int k=0;PATS[k];k++){
      char *p=strstr(aa,PATS[k]);
      if(p){ int pos=(int)(p-aa); printf("HIT %s %s (%s fr%d pos=%d)\n",PATS[k],h,st,fr,pos); }
    }
  }
}
void proc(const char *s, int n){
  if(n<24) return;
  scan_seq(hdr,s,n,"+");
  static const char rc[4]={'A','G','T','C'};
  for(int i=0;i<n;i++){ int b=bmap[(unsigned char)s[n-1-i]]; rev[i]=(b<0)?'N':rc[b]; }
  rev[n]=0; scan_seq(hdr,rev,n,"-");
}
int main(void){
  init_cod(); char line[65536]; int n=0,recs=0; hdr[0]=0;
  while(fgets(line,sizeof(line),stdin)){
    if(line[0]=='>'){ if(n>0) proc(seq,n); n=0; recs++; strncpy(hdr,line+1,180); hdr[180]=0; char *sp=strpbrk(hdr," \t\r\n"); if(sp)*sp=0; }
    else { int l=(int)strlen(line); while(l>0&&(line[l-1]=='\n'||line[l-1]=='\r'))l--; if(n+l<1999990){ memcpy(seq+n,line,l); n+=l; } }
  }
  if(n>0) proc(seq,n);
  fprintf(stderr,"Scanned %d tx\n",recs); return 0;
}
