/* C99. Exact integer arithmetic; no floating point. */
typedef long long I;
typedef unsigned char byte;
typedef struct {int f[2][5][5];} Vec;
static Vec F[125][125];
static int S[251][501];
static int P[125][5];
static int init=0;
static void prepare(void){
 if(init)return;
 for(int p=0;p<125;p++)
  for(int y=0;y<5;y++)P[p][y]=(p/25*y*y*y*y+p/5%5*y*y*y+p%5*y*y)%5;
 for(int p=0;p<125;p++)for(int q=0;q<125;q++)
 for(int j=1;j<=2;j++)for(int e=0;e<5;e++)for(int y=0;y<5;y++){
    int s=P[q][(y+e+j)%5]-P[q][(y+e)%5]-P[p][(y+j)%5]+P[p][y];
    F[p][q].f[j-1][e][(s+10)%5]++;
 }
 // nearest to 10000*G. 223606798 / 10^8 differs from sqrt(5) by < 1e-8.
 for(int a=0;a<=250;a++)for(int b=-250;b<=250;b++){
    I n=(I)200*b*223606798;
    S[a][250+b]=200*(5*a-250)+(n>=0?n+50000000:n-50000000)/100000000;
 }
 init=1;
}
static void gram(Vec *a,Vec *b,int *row){
 int C[2][5]={0};
 for(int j=0;j<2;j++)for(int e=0;e<5;e++)for(int u=0;u<5;u++)for(int v=0;v<5;v++)
  C[j][(u-v+5)%5]+=a->f[j][e][u]*b->f[j][e][v];
 for(int d=0;d<5;d++){
   int n0=0,n1=0;
   for(int j=0;j<2;j++){
     int k=(10-(j+1)*d)%5;
     n0+=C[j][k]; n1+=C[j][(k+1)%5]+C[j][(k+4)%5];
   }
   row[d]=S[n0][n0+2*n1];
 }
}
typedef struct {int H[5][5][5];} Data;
static void build(Data *M,int* p,int h){
 Vec *v[5];
 for(int i=0;i<5;i++)v[i]=&F[p[i]][p[(i+h)%5]];
 for(int i=0;i<5;i++)for(int j=i;j<5;j++)gram(v[i],v[j],M->H[i][j]);
}
static int psd(Data *T,int *d,int h){
 int e[5]; I A[5][5];
 for(int i=0;i<5;i++) e[i]=(d[(i+h)%5]-d[i]+5)%5;
 for(int i=0;i<5;i++)for(int j=i;j<5;j++)
   A[i][j]=T->H[i][j][(e[i]-e[j]+5)%5]-400-(i==j?5:0);
 for(int k=0;k<5;k++){
  if(A[k][k]<1||A[k][k]>200000)return 0;
  for(int i=k+1;i<5;i++)if(A[k][i]>200000||A[k][i]< -200000)return 0;
  for(int i=k+1;i<5;i++) for(int j=i;j<5;j++)
   A[i][j]-=A[k][i]*A[k][j]/A[k][k]+(i==j?5:0);
 }
 return 1;
}

static int lag(Data *T,int *d,int h){
 int e[5]; I A[6][6];
 for(int i=0;i<5;i++)e[i]=(d[(i+h)%5]-d[i]+5)%5;
 for(int i=0;i<5;i++){
  for(int j=i;j<5;j++){
   I g=T->H[i][j][(e[i]-e[j]+5)%5];
   A[i][j]=(h?2*g:g-40000)+(i==j?4988:0);
  }
  A[i][5]=10000;
 }
 A[5][5]=0;
 for(int k=0;k<5;k++){
  if(A[k][k]<1||A[k][k]>500000)return 999999;
  for(int i=k+1;i<=5;i++)if(A[k][i]>500000||A[k][i]< -500000)return 999999;
  for(int i=k+1;i<=5;i++) for(int j=i;j<=5;j++)
    A[i][j]-=A[k][i]*A[k][j]/A[k][k]+(i==j?6:0);
 }
 if(A[5][5]< -400000)return 999999;
 return (int)-A[5][5];
}
#ifdef _WIN32
__declspec(dllexport)
#endif
int run(byte *ab,int start,int end, int *fails,int cap){
 prepare();int f=0;
 for(int it=start;it<end;it++){
  int p[5]; for(int i=0;i<5;i++)p[i]=25*ab[it*10+i]+5*ab[it*10+i+5];
  int base[5]; for(int i=0;i<5;i++)base[i]=p[i];
  for(int c=0;c<625;c++){
   int rem=c;for(int i=1;i<5;i++) {p[i]=base[i]+rem%5;rem/=5;}
   Data x,y,t;build(&x,p,1);int done=0,V0=0;
   int d[5]={0};
   for(int l=0;l<125;l++){
     d[2]=l%5;d[3]=l/5%5;d[4]=l/25;
     if(psd(&x,d,1))continue;
     if(!done){build(&y,p,2);done=1;}
     if(psd(&y,d,2))continue;
     if(!V0){build(&t,p,0);V0=lag(&t,d,0);}
     if(V0+2*lag(&x,d,1)+2*lag(&y,d,2)<354838)continue;
     // For nonnegative squared amplitudes it suffices that (G0-4J)_ij >= 0.1.
     int ok=1;
     for(int i=0;i<5;i++)for(int j=i;j<5;j++)
       if(t.H[i][j][0]<41001)ok=0;
     if(ok)continue;
     if(f<cap)fails[f]=(it*625+c)*125+l;
     f++;
   }
  }
 }
 return f;
}

#ifdef _WIN32
__declspec(dllexport)
#endif
void getGram(int *p,int *d,int h,int *out){
  prepare();Data m;build(&m,p,h);
  int e[5];
  for(int i=0;i<5;i++)e[i]=(d[(i+h)%5]-d[i]+5)%5;
  for(int i=0;i<5;i++)for(int j=i;j<5;j++)
    out[5*i+j]=out[5*j+i]=m.H[i][j][(e[i]-e[j]+5)%5];
}
