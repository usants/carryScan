/* xinfo: read VCF lines on stdin, print CHROM POS REF ALT FILTER and the INFO values of the keys given as args (or '.'). */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
int main(int argc,char**argv){
  size_t cap=1<<20; char*line=malloc(cap); ssize_t n;
  int nk=argc-1; size_t*kl=malloc(sizeof(size_t)*nk);
  for(int i=0;i<nk;i++) kl[i]=strlen(argv[i+1]);
  const char**val=malloc(sizeof(char*)*nk); size_t*vl=malloc(sizeof(size_t)*nk);
  while((n=getline(&line,&cap,stdin))>0){
    if(line[0]=='#') continue;
    if(line[n-1]=='\n') line[--n]=0;
    char*f[8]; int k=0; char*p=line; f[k++]=p;
    while(k<8 && (p=strchr(p,'\t'))){*p++=0; f[k++]=p;}
    if(k<8) continue;
    char*t=strchr(f[7],'\t'); if(t)*t=0;
    for(int i=0;i<nk;i++){val[i]=".";vl[i]=1;}
    char*s=f[7];
    while(s&&*s){
      char*e=strchr(s,';'); size_t len=e?(size_t)(e-s):strlen(s);
      char*eq=memchr(s,'=',len);
      size_t keyl=eq?(size_t)(eq-s):len;
      for(int i=0;i<nk;i++) if(keyl==kl[i] && !memcmp(s,argv[i+1],keyl)){ if(eq){val[i]=eq+1;vl[i]=len-keyl-1;} else {val[i]="1";vl[i]=1;} }
      s=e?e+1:0;
    }
    fputs(f[0],stdout);putchar('\t');fputs(f[1],stdout);putchar('\t');fputs(f[3],stdout);putchar('\t');fputs(f[4],stdout);putchar('\t');fputs(f[6],stdout);
    for(int i=0;i<nk;i++){putchar('\t');fwrite(val[i],1,vl[i],stdout);}
    putchar('\n');
  }
  return 0;
}
