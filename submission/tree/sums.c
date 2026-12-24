/* Vertex-field recurrence. D tables contain delta times the branch density at scale 2^35. */
#include "tables.h"
typedef struct { int count; int of[LABELS][MESSAGES][MESSAGES]; } Types;
static u32 density[POINTS][POINTS];
typedef u32 Messages[POINTS][MESSAGES][POINTS];
typedef u32 Endpoints[POINTS][POINTS][MAX_TYPES];
static Messages p, next;
static Endpoints last, previous;
static void read_types(Types *types) {
    types->count = read_index(MAX_TYPES + 1);
    for (int l=0;l<LABELS;l++) for(int a=0;a<MESSAGES;a++) for(int b=0;b<MESSAGES;b++)
        types->of[l][a][b] = read_index(types->count);
}
/* Compute all rows at a fixed x by convolution in the sum of the two child coordinates. */
static void step(const Types *types, u32 (*dest)[POINTS][MAX_TYPES], FILE *file) {
    for(int x=0;x<POINTS;x++){
        u64 inner[MAX_TYPES][PAIRS]={{0}};
        u64 row[MAX_TYPES][POINTS]={{0}};
        int lo[MESSAGES],hi[MESSAGES];
        for(int j=0;j<MESSAGES;j++){
            int i=0,k=POINTS-1;
            while(i<POINTS&&!p[x][j][i])i++;
            while(k>=0&&!p[x][j][k])k--;
            lo[j]=i;hi[j]=k;
        }
        /* A pinned label ignores both incoming messages. */
        for(int l=0;l<LABELS;l+=LABELS-1){
            int r=types->of[l][0][0];
            for(int a=0;a<MESSAGES;a++)for(int b=0;b<MESSAGES;b++) assert(types->of[l][a][b]==r);
            for(int y=0;y<POINTS;y++)
                row[r][y]+=times((u64)density[x][y]<<35,label[x][l]);
        }
        int active[LABELS],count=0;
        for(int l=1;l<LABELS-1;l++)if(label[x][l])active[count++]=l;
        for(int j=0;count&&j<MESSAGES;j++)if(lo[j]<=hi[j])
            for(int k=0;k<=j;k++)if(lo[k]<=hi[k]){
                u64 co[PAIRS]={0};
                for(int i=lo[j];i<=hi[j];i++)if(p[x][j][i])
                    add_multiple(co+i,p[x][j][i]*(k==j?1:2),p[x][k],lo[k],hi[k]);
                for(int i=0;i<count;i++){
                    int l=active[i],r=types->of[l][j][k];
                    assert(types->of[l][k][j]==r);
                    for(int w=lo[j]+lo[k];w<=hi[j]+hi[k];w++)
                        inner[r][w]+=times(co[w],label[x][l]);
                }
            }
        for(int r=0;r<types->count;r++)for(int w=0;w<PAIRS;w++)if(inner[r][w]){
            int y=first[x]-w;
            for(int i=max(0,-y);i<min(BAND,POINTS-y);i++)
                row[r][y+i]+=times(inner[r][w],noise[x][i]);
        }
        if(dest){
            for(int y=0;y<POINTS;y++)for(int r=0;r<types->count;r++)
                dest[x][y][r]=row[r][y]>>35;
        }else{
            u32 tails[POINTS][MESSAGES];
            for(int y=0;y<POINTS;y++){
                u128 sum=0;u32 assigned=0;
                for(int m=MESSAGES-1;m>=0;m--){
                    sum+=row[m][y];
                    u32 total=(sum>>35)>density[x][y]?density[x][y]:(u32)(sum>>35);
                    tails[y][m]=total;
                    assert(total>=assigned);
                    next[y][m][x]=(m==0?density[x][y]:total)-assigned;
                    assigned=total;
                }
            }
            if(file&&fwrite(tails,sizeof tails,1,file)!=1)exit(2);
        }
    }
    if(!dest)memcpy(p,next,sizeof p);
}
int main(int argc,char **argv){
    FILE *file=argc==2?fopen(argv[1],"wb"):NULL;
    if(!file)exit(2);
    read_tables();
    int rounds=read_number(),written=read_number(),base=read_index(MESSAGES);
    Types normal,final;
    read_types(&normal);read_types(&final);
    for(int x=0;x<POINTS;x++)for(int y=0;y<POINTS;y++)
        p[y][base][x]=density[x][y]=read_number();
    for(int k=0;k<rounds;k++){
        if(k+1==rounds)step(&final,previous,NULL);
        step(&normal,NULL,k+1==written?file:NULL);
    }
    if(fclose(file))exit(2);
    step(&final,last,NULL);
    for(int pass=0;pass<2;pass++){
        u128 joint[MAX_TYPES][MAX_TYPES]={{0}};
        u32 (*left)[POINTS][MAX_TYPES]=pass&&!base?previous:last;
        u32 (*right)[POINTS][MAX_TYPES]=pass&&base?last:previous;
        for(int x=0;x<POINTS;x++)for(int y=0;y<POINTS;y++)if(density[x][y]&&density[y][x])
            for(int i=0;i<final.count;i++)if(left[x][y][i])
                for(int j=0;j<final.count;j++)
                    joint[i][j]+=(u64)left[x][y][i]*right[y][x][j];
        for(int i=0;i<final.count;i++)for(int j=0;j<final.count;j++)
            printf("%" PRIu64 "\n",(u64)(joint[i][j]>>8));
    }
}
