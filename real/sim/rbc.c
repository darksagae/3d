// Red-cell membrane simulation (position-based dynamics): edge springs, bending, area + volume conservation,
// Poiseuille-like plasma drag, vessel wall and cell-cell contact, sickled cells = stiff shape matching + wall adhesion.
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
typedef struct{float x,y,z;}V; static inline V s(V a,V b){return(V){a.x-b.x,a.y-b.y,a.z-b.z};} static inline V ad(V a,V b,float k){return(V){a.x+k*b.x,a.y+k*b.y,a.z+k*b.z};}
static inline float d(V a,V b){return a.x*b.x+a.y*b.y+a.z*b.z;} static inline V cr(V a,V b){return(V){a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x};}
static float sm(float u){u=u<0?0:u>1?1:u;return u*u*(3-2*u);}
static float SP=2.2f,W=2.6f,NR=1.02f; static float R(float x){return NR+(W-NR)*(1-sm((x+3.2f)/2.6f)+sm((x-5.2f)/2.6f));}
int main(int c,char**v){ // rbc mesh.bin init.bin out.bin frames sub dt
 FILE*f=fopen(v[1],"rb");int nv,nf,ne,nb;fread(&nv,4,1,f);fread(&nf,4,1,f);fread(&ne,4,1,f);fread(&nb,4,1,f);
 int*F=malloc(12*nf),*E=malloc(8*ne),*B=malloc(8*nb);V*r0=malloc(12*nv),*r1a=malloc(12*nv*64),*r1;fread(r0,12,nv,f);fread(F,12,nf,f);fread(E,8,ne,f);fread(B,8,nb,f);fclose(f);
 f=fopen(v[2],"rb");int N;fread(&N,4,1,f);V*x=malloc(12*nv*N),*p=malloc(12*nv*N),*u=calloc(nv*N,12);fread(x,12,nv*N,f);float*ts=malloc(4*N);fread(ts,4,N,f);fread(r1a,12,nv*N,f);fclose(f);
 int fr=atoi(v[4]),sub=atoi(v[5]);float dt=atof(v[6]);SP=atof(v[7]);f=fopen(v[3],"wb");
 float vol0=0;for(int i=0;i<nf;i++)vol0+=d(r0[F[3*i]],cr(r0[F[3*i+1]],r0[F[3*i+2]]))/6;
 float*k=calloc(N,4),*v1=calloc(N,4);for(int n=0;n<N;n++)for(int i=0;i<nf;i++){V*r=r1a+n*nv;v1[n]+=d(r[F[3*i]],cr(r[F[3*i+1]],r[F[3*i+2]]))/6;}float dp=1;V*g=malloc(12*nv);
 for(int q=0;q<fr;q++){for(int h=0;h<sub;h++){float t=(q+h/(float)sub)/24.f;
  // flow slows when cells jam in the throat
  float jam=0;for(int n=0;n<N;n++){float cx=0;for(int i=0;i<nv;i++)cx+=x[n*nv+i].x;cx/=nv;if(k[n]>.5f&&cx>-4.2f&&cx<2.5f)jam+=1;}
  float tgt=1.f/(1.f+3.f*jam);dp+=(tgt-dp)*.002f;
  for(int n=0;n<N;n++){k[n]=sm((t-ts[n])/1.6f);r1=r1a+n*nv;V*X=x+n*nv,*P=p+n*nv,*U=u+n*nv;
   for(int i=0;i<nv;i++){float rr=R(X[i].x),q2=(X[i].y*X[i].y+X[i].z*X[i].z)/(rr*rr);if(q2>1)q2=1;float vf=SP*dp*(NR*NR/(rr*rr)*.55f+.45f)*(1-.8f*q2)*1.5f;
     float dr=1-expf(-14*dt);U[i].x+=(vf-U[i].x)*dr;U[i].y*=1-dr*.7f;U[i].z*=1-dr*.7f;P[i]=ad(X[i],U[i],dt);}
   float kk=k[n],stiff=.55f,bk=.24f;
   for(int it=0;it<4;it++){
    for(int e=0;e<ne;e++){int a=E[2*e],b=E[2*e+1];V D=s(P[b],P[a]);float L=sqrtf(d(D,D))+1e-9f;V q0=s(r0[b],r0[a]),q1=s(r1[b],r1[a]);float L0=(1-kk)*sqrtf(d(q0,q0))+kk*sqrtf(d(q1,q1));float w=stiff*.5f*(L-L0)/L;P[a]=ad(P[a],D,w);P[b]=ad(P[b],D,-w);}
    for(int e=0;e<nb;e++){int a=B[2*e],b=B[2*e+1];V D=s(P[b],P[a]);float L=sqrtf(d(D,D))+1e-9f;V q0=s(r0[b],r0[a]),q1=s(r1[b],r1[a]);float L0=(1-kk)*sqrtf(d(q0,q0))+kk*sqrtf(d(q1,q1));float w=(bk+.6f*kk)*.5f*(L-L0)/L;P[a]=ad(P[a],D,w);P[b]=ad(P[b],D,-w);}
    float vol=0;V o={0,0,0};for(int i=0;i<nv;i++)o=ad(o,P[i],1.f/nv);memset(g,0,12*nv);
    for(int i=0;i<nf;i++){int a=F[3*i],b=F[3*i+1],e=F[3*i+2];V A=s(P[a],o),Bb=s(P[b],o),Cc=s(P[e],o);vol+=d(A,cr(Bb,Cc))/6;g[a]=ad(g[a],cr(Bb,Cc),1/6.f);g[b]=ad(g[b],cr(Cc,A),1/6.f);g[e]=ad(g[e],cr(A,Bb),1/6.f);}
    float G=1e-9f;for(int i=0;i<nv;i++)G+=d(g[i],g[i]);float l=-(vol-(.80f*vol0*(1-kk)+v1[n]*kk))/G*.6f;for(int i=0;i<nv;i++)P[i]=ad(P[i],g[i],l);
    if(kk>.02f){ // shape matching to the sickled rest shape (polar decomposition by iteration)
      V co={0,0,0},c1={0,0,0};for(int i=0;i<nv;i++){co=ad(co,P[i],1.f/nv);c1=ad(c1,r1[i],1.f/nv);}
      double A[3][3]={{0}};for(int i=0;i<nv;i++){V a=s(P[i],co),b=s(r1[i],c1);double aa[3]={a.x,a.y,a.z},bb[3]={b.x,b.y,b.z};for(int m=0;m<3;m++)for(int w=0;w<3;w++)A[m][w]+=aa[m]*bb[w];}
      double sc=0;for(int m=0;m<9;m++)sc+=A[m/3][m%3]*A[m/3][m%3];sc=1/sqrt(sc/3+1e-12);for(int m=0;m<9;m++)A[m/3][m%3]*=sc;
      for(int w=0;w<14;w++){double D[3][3];double det=0;for(int i=0;i<3;i++)for(int j=0;j<3;j++){int i1=(i+1)%3,i2=(i+2)%3,j1=(j+1)%3,j2=(j+2)%3;D[i][j]=A[i1][j1]*A[i2][j2]-A[i1][j2]*A[i2][j1];}for(int j=0;j<3;j++)det+=A[0][j]*D[0][j];if(fabs(det)<1e-7)break;for(int i=0;i<9;i++)A[i/3][i%3]=.5*(A[i/3][i%3]+D[i/3][i%3]/det);}
      float al=.35f*kk;for(int i=0;i<nv;i++){V b=s(r1[i],c1);V T={co.x+(float)(A[0][0]*b.x+A[0][1]*b.y+A[0][2]*b.z),co.y+(float)(A[1][0]*b.x+A[1][1]*b.y+A[1][2]*b.z),co.z+(float)(A[2][0]*b.x+A[2][1]*b.y+A[2][2]*b.z)};P[i]=ad(P[i],s(T,P[i]),al);}}
    for(int i=0;i<nv;i++){float rr=R(P[i].x)-.06f,q=sqrtf(P[i].y*P[i].y+P[i].z*P[i].z);if(q>rr){float w=rr/q;P[i].y*=w;P[i].z*=w;if(kk>.4f){P[i].x+=(X[i].x-P[i].x)*.55f*kk;}else P[i].x+=(X[i].x-P[i].x)*.02f;}}
   }}
  // cell-cell contact (vertex-vertex with grid of cells)
  for(int a=0;a<N;a++)for(int b=a+1;b<N;b++){V ca={0,0,0},cb={0,0,0};for(int i=0;i<nv;i+=4){ca=ad(ca,p[a*nv+i],4.f/nv);cb=ad(cb,p[b*nv+i],4.f/nv);}V D=s(ca,cb);if(d(D,D)>22)continue;
    for(int i=0;i<nv;i++){V*A=&p[a*nv+i];V q=s(*A,cb);if(d(q,q)>6.5f)continue;for(int j=0;j<nv;j++){V*Bb=&p[b*nv+j];V e=s(*A,*Bb);float L2=d(e,e);if(L2<.0676f&&L2>1e-9f){float L=sqrtf(L2),w=.5f*(.26f-L)/L;*A=ad(*A,e,w);*Bb=ad(*Bb,e,-w);}}}}
  for(int i=0;i<nv*N;i++){V q=s(p[i],x[i]);float m=sqrtf(d(q,q));if(m>.12f)q=(V){q.x*.12f/m,q.y*.12f/m,q.z*.12f/m};u[i]=(V){q.x/dt,q.y/dt,q.z/dt};x[i]=ad(x[i],q,1);}
 }fwrite(x,12,nv*N,f);if(q%24==0){fprintf(stderr,"%d dp %.2f\n",q,dp);}}
 fclose(f);}
