#define _Static_assert static_assert
#define restrict __restrict__
/* Branch events with a specified outgoing message and specified reverse argument.
   All operations on probability masses are integer lower bounds. */
#include "tables.h"
#include <array>
#include <vector>
#include <ctime>
#include <utility>
using std::vector;
constexpr int B=MESSAGES,D=B*B,H=380,Q=POINTS;
struct Interval {
    int lo=Q,hi=-1,id=0;
    vector<u32> a;
    void assign(const u32 *v) {
        lo=0;hi=Q-1;
        while(lo<=hi&&!v[lo])lo++;
        while(lo<=hi&&!v[hi])hi--;
        if(lo<=hi)a.assign(v+lo,v+hi+1);
    }
};
struct Inputs {
    int stride;
    vector<Interval> p;
    Inputs(int stride=0):stride(stride),p(stride*(2*H+1)){}
    const Interval &get(int s,int k)const{return p[(s+H)*stride+(stride==B?k/B:k)];}
};
struct Pair {int a,b;};
using Dense=vector<u32>;
static Inputs in[17];
static vector<Pair> terms[2][LABELS][D];
static int msg[LABELS][B][B], threshold[LABELS][B][B];
static void initialize(){
  for(auto&l:msg)for(auto&a:l)for(int&b:a)b=read_index(B);
  for(auto&l:threshold)for(auto&a:l)for(int&b:a)b=read_index(B+1);
  for(int l=0;l<LABELS;l++)for(int a=0;a<B;a++)for(int b=0;b<B;b++)for(int n=0;n<B;n++)
    terms[n>=threshold[l][a][b]][l][msg[l][a][b]*B+n].push_back({a*B+msg[l][b][n],b*B+msg[l][a][n]});
}
static Dense stable(char*path1,char*path2){
    FILE *fp[2]={fopen(path1,"rb"),fopen(path2,"rb")}; assert(fp[0]&&fp[1]);
    constexpr int NM=Q*Q*B;
    Dense a(NM),b(NM),q(NM);vector<int64_t> loss(NM);
    u32 density[Q];for(auto&x:density)x=read_number();
    for(int k=0;k<10;k++){
        assert(fread(a.data(),sizeof(u32),NM,fp[0])==NM);
        assert(fread(b.data(),sizeof(u32),NM,fp[1])==NM);
        for(int x=0;x<Q;x++)for(int y=0;y<Q;y++)for(int m=0;m<B;m++){
            int i=(x*Q+y)*B+m,j=NM-1-i;
            int64_t t=density[x];
            if(k<9){
                if(m)loss[i]+=t-a[i]-b[j+1];
                if(m+1<B)loss[i]+=t-a[i+1]-b[j];
            }else{
                int64_t n=int64_t(a[i])+b[j]-t-loss[i];
                q[i]=n>0?n:0;
            }
        }
    }
    for(auto f:fp)fclose(f);
    return q;
}
static Inputs project(const Dense &d,int stride){
    Inputs out(stride);
    vector<u32> block(stride*Q);
    for(int s=-H;s<=H;s++){
        for(int x=0;x<Q;x++){
            int z=s+3*MAX_X-x;
            u64 sum[D]={};
            if(z>=0&&z<PAIRS){
                int y=first[z]+MAX_X;
                for(int i=max(0,-y);i<min(BAND,Q-y);i++){
                    u64 w=noise[z][i]>>31;
                    const u32 *v=d.data()+(x*Q+y+i)*stride;
                    for(int t=0;t<stride;t++)sum[t]+=w*v[t];
                }
            }
            for(int t=0;t<stride;t++)block[t*Q+x]=sum[t]>>32;
        }
        for(int t=0;t<stride;t++){
            auto &v=out.p[(s+H)*stride+t];
            v.assign(block.data()+t*Q);
            v.id=t;
            if(stride==D)for(int j=t-t%B;j<t;j++){
                const auto &u=out.p[(s+H)*stride+j];
                if(v.lo==u.lo&&v.a==u.a){v.id=j;break;}
            }
        }
    }
    return out;
}
struct Case {int a,b;};
struct Cached {int lo,hi;u64 acc[PAIRS];};
static Cached cache[7000]; static int slots[3][D][D];
static void convolve(u64*acc,const Interval &a,const Interval &b,int z0,int z1){
    if(b.hi<b.lo)return;
    for(int x=max(a.lo,z0-b.hi);x<=min(a.hi,z1-b.lo);x++){
        u32 w=a.a[x-a.lo];if(w)add_multiple(acc+x+b.lo,w,b.a.data(),max(0,z0-x-b.lo),min(b.hi,z1-x)-b.lo);
    }
}
static Dense vertex(int id,int sign,std::initializer_list<Case> cases,int mode=0){
    double start=clock()/(double)CLOCKS_PER_SEC;
    fprintf(stderr,"Vertex %d start at %.1f s\n",id,start);
    Dense d(Q*Q*D);
    vector<u64> inner(PAIRS*D);
    for(int s=-H;s<=H;s++){
        assert(cases.size()<=3);int next=1;
        memset(slots,0,sizeof slots);
        const u64 *lambda=label[s+3*MAX_X];
        int z0=max(0,s+MAX_X),z1=min(PAIRS-1,s+3*MAX_X);
        for(int t=0;t<D;t++){
            auto out=inner.data()+t*PAIRS;
            std::fill(out+z0,out+z1+1,0);
            for(int l=0;l<LABELS;l++)if((lambda[l]>>33)&&!terms[sign][l][t].empty()){
                int ci=-1;
                for(auto [li,ri]:cases){
                    ++ci;
                    u64 conv[PAIRS]={0};
                    int zlo=PAIRS,zhi=-1;
                    for(auto [a,b]:terms[sign][l][t]){
                       const auto &u=in[li].get(s,a),&v=in[ri].get(s,b);
                       if(u.hi<u.lo||v.hi<v.lo)continue;
                       zlo=min(zlo,u.lo+v.lo);zhi=max(zhi,u.hi+v.hi);
                       if(li!=ri && in[li].stride==D && in[ri].stride==D && next>=7000){
                          convolve(conv,u,v,z0,z1);
                          continue;
                       }
                       int ui=u.id,vi=v.id;
                       if(li==ri&&ui>vi)std::swap(ui,vi);
                       int &idx=slots[ci][ui][vi];
                       if(!idx && next<7000){
                          idx=next++;auto &cc=cache[idx];
                          cc.lo=max(z0,u.lo+v.lo);cc.hi=min(z1,u.hi+v.hi);
                          if(cc.lo<=cc.hi){
                            std::fill(cc.acc+cc.lo,cc.acc+cc.hi+1,0);
                            convolve(cc.acc,u,v,z0,z1);
                          }
                       }
                       if(!idx)convolve(conv,u,v,z0,z1);
                       else{
                          auto &cc=cache[idx];
                          for(int z=cc.lo;z<=cc.hi;z++)conv[z]+=cc.acc[z];
                       }
                    }
                    for(int z=max(z0,zlo);z<=min(z1,zhi);z++)out[z]+=times(conv[z],lambda[l])*(li==ri?1:2);
                }
            }
        }
        for(int z=z0;z<=z1;z++){
            int x=first[z]+MAX_X,y=s+3*MAX_X-z;
            int i0=max(0,-x),i1=min(BAND,Q-x);
            for(int t=0;t<D;t++){
                u64 v=inner[t*PAIRS+z];if(!v)continue;
                for(int i=i0;i<i1;i++){
                    u32 &q=d[((x+i)*Q+y)*D+t];q+=times(v,noise[z][i])>>32;
                }
            }
        }
    }
    if(mode==0)in[id]=project(d,D);
    fprintf(stderr,"Vertex %d time %.1f s\n",id,clock()/(double)CLOCKS_PER_SEC-start);
    if(mode==0)return {};
    return d;
}
static void edge(const Dense &a,const Dense &b){
    u128 sum=0;
    for(int x=0;x<Q;x++)for(int y=0;y<Q;y++)for(int m=0;m<B;m++)for(int n=0;n<B;n++)
        sum+=(u64)a[(x*Q+y)*D+m*B+n]*b[(y*Q+x)*D+n*B+m];
    printf("%" PRIu64 "\n",(u64)(sum>>14));fflush(stdout);
}
int main(int argc,char**argv){
    assert(argc==3);read_tables();initialize();
    in[0]=project(stable(argv[1],argv[2]),B);
    vertex(1,1,{{0,0}});vertex(2,0,{{0,0}});
    in[0]=Inputs();
    vertex(3,1,{{1,1}});vertex(4,0,{{2,2}});
    vertex(5,1,{{1,2}});vertex(6,0,{{2,1}});
    vertex(7,0,{{4,4},{4,6},{2,1}});
    vertex(8,1,{{3,3},{3,5}});
    in[3]=in[4]=in[5]=Inputs();
    vertex(9,0,{{7,7}});vertex(10,1,{{8,8}});
    in[7]=in[8]=Inputs();
    vertex(11,1,{{1,9}});
    {
        auto a=vertex(13,0,{{6,6}},1);
        auto b=vertex(15,0,{{2,1}},1);
        edge(a,b);
    }
    in[6]=Inputs();
    {
        auto a=vertex(14,1,{{11,11}},1);
        auto b=vertex(16,1,{{1,9}},1);
        edge(a,b);edge(b,b);
    }
    {
        auto a=vertex(12,0,{{2,10}},1);edge(a,a);
    }
}
