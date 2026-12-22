/* obs80 ids.bin out.bin < obs80 lines. Keeps CCD/CMOS ground astrometry since 1995 of the numbered asteroids flagged in ids.bin (1 byte per number).
   Record (32 bytes): int32 number; float mag; double utc days since JD 2455197.5; float unused; int32 ra (units 0.5e-3 arcsec); int32 dec; uint16 station; char catalogue; char type. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
typedef struct {double t; int ra,de,num; float mag; unsigned short st; char cat,typ,band,note,ast,pad;} rec;
static double num(const char*l,int a,int b){char s[16];int k=0;for(int i=a;i<b;i++) if(l[i]!=' ') s[k++]=l[i]; s[k]=0; if(!k) return NAN; char*e; double v=strtod(s,&e); return *e?NAN:v;}
static long days(int y,int m,int d){ if(m<=2){y--;m+=12;} long a=y/100,b=2-a+a/4; return (long)floor(365.25*(y+4716))+(long)floor(30.6001*(m+1))+d+b-1524; }
static int b62(char c){ if(c>='0'&&c<='9')return c-'0'; if(c>='A'&&c<='Z')return c-'A'+10; if(c>='a'&&c<='z')return c-'a'+36; return -1;}
int main(int c,char**v){
  static unsigned char id[4000000]; FILE*f=fopen(v[1],"rb"); size_t ni=fread(id,1,sizeof id,f); fclose(f); f=fopen(v[2],"wb"); static char bf[1<<22]; setvbuf(f,bf,_IOFBF,sizeof bf);
  static char l[4096]; long n=0,k=0; long nb[4]={0};
  while(fgets(l,sizeof l,stdin)){ n++; size_t L=strlen(l); if(L<80) continue; int x;
    if(l[0]=='~'){ x=b62(l[1])*238328+b62(l[2])*3844+b62(l[3])*62+b62(l[4])+620000; }
    else { int h=b62(l[0]); if(h<0) continue; x=h*10000+atoi((char[]){l[1],l[2],l[3],l[4],0}); }
    if(x<=0||x>=(int)ni||!id[x]) continue;
    char ty=l[14]; if(!(ty=='C'||ty=='B'||ty=='c'||ty=='D'||ty=='N'||ty=='Z'||ty=='W'||ty=='w'||ty=='z'||ty=='d')) {nb[0]++;continue;}
    int y=(int)num(l,15,19); if(y<1995) {nb[1]++;continue;}
    double m=num(l,20,22),d=num(l,23,32),a=num(l,32,34),b=num(l,35,37),s=num(l,38,44),p=num(l,45,47),q=num(l,48,50),r=num(l,51,56); 
    if(!(m==m&&d==d&&a==a&&b==b&&s==s&&p==p&&q==q&&r==r)) {nb[2]++;continue;}
    int S=0; for(int i=77;i<80;i++){int h=b62(l[i]); if(h<0){S=-1;break;} S=S*36+(h>35?0:h);} if(S<0) continue;
    rec R; memset(&R,0,sizeof R); R.num=x; R.t=(double)(days(y,(int)m,0)-2455198)+d; /* JD0=2455197.5: calendar day d=1.0 2010-01 -> days()-... */
    R.ra=(int)llround((a*3600+b*60+s)*15*1000); R.de=(int)llround((p*3600+q*60+r)*1000)*(l[44]=='-'?-1:1);
    double g=num(l,65,70); R.mag=(float)g; R.band=l[70]; R.cat=l[71]; R.st=(unsigned short)S; R.typ=ty; R.note=l[13]; R.ast=l[12];
    fwrite(&R,sizeof R,1,f); k++; }
  fclose(f); fprintf(stderr,"lines %ld kept %ld type %ld old %ld bad %ld size %zu\n",n,k,nb[0],nb[1],nb[2],sizeof(rec)); }
