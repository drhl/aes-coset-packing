from pathlib import Path
work = Path(__file__).resolve().parent
source = (work / "baseline_suite1.c").read_text()
prefix = source[:source.index("/* ============================================================================\n * SUITE 1:")]
prefix = prefix.replace("#include <omp.h>", "#include <omp.h>\n#include <cuda_runtime.h>\n#include <math.h>")
program = r'''
static uint8_t host_w5_observable(const uint8_t pt[16], const uint8_t rks[][16]) {
    uint8_t st[16];
    for (int b=0;b<16;b++) st[b]=pt[b]^rks[0][b];
    for (int r=1;r<=5;r++) {
        uint8_t y[16],z[16],w[16];
        for(int b=0;b<16;b++) y[b]=SBOX[st[b]];
        shift_rows(y,z); mix_columns(z,w);
        if(r==5) return w[12]^w[13];
        for(int b=0;b<16;b++) st[b]=w[b]^rks[r][b];
    }
    return 0;
}

__constant__ uint8_t d_SBOX[256], d_ISBOX[256];
__constant__ uint8_t d_GM9[256],d_GM11[256],d_GM13[256],d_GM14[256];
__constant__ uint8_t d_RKS[5][16];

struct HitResult {
    int found;
    uint8_t base_p[16],w1_const[3],selected_w1,active_a;
    uint64_t set_index;
};

__device__ inline uint8_t d_xtime(uint8_t x) {
    return (uint8_t)((x<<1)^((x&0x80)?0x1b:0));
}
__device__ inline uint8_t d_mul2(uint8_t x) { return d_xtime(x); }
__device__ inline uint8_t d_mul3(uint8_t x) { return d_xtime(x)^x; }

__device__ void d_mix_columns(const uint8_t in[16],uint8_t out[16]) {
    for(int c=0;c<4;c++) {
        uint8_t a0=in[4*c],a1=in[4*c+1],a2=in[4*c+2],a3=in[4*c+3];
        out[4*c]=d_mul2(a0)^d_mul3(a1)^a2^a3;
        out[4*c+1]=a0^d_mul2(a1)^d_mul3(a2)^a3;
        out[4*c+2]=a0^a1^d_mul2(a2)^d_mul3(a3);
        out[4*c+3]=d_mul3(a0)^a1^a2^d_mul2(a3);
    }
}
__device__ void d_shift_rows(const uint8_t in[16],uint8_t out[16]) {
    out[0]=in[0];out[1]=in[5];out[2]=in[10];out[3]=in[15];
    out[4]=in[4];out[5]=in[9];out[6]=in[14];out[7]=in[3];
    out[8]=in[8];out[9]=in[13];out[10]=in[2];out[11]=in[7];
    out[12]=in[12];out[13]=in[1];out[14]=in[6];out[15]=in[11];
}
__device__ void d_invert_r1_col3(const uint8_t w1[4],const uint8_t k0[4],uint8_t p[4]) {
    uint8_t z[4];
    z[0]=d_GM14[w1[0]]^d_GM11[w1[1]]^d_GM13[w1[2]]^d_GM9[w1[3]];
    z[1]=d_GM9[w1[0]]^d_GM14[w1[1]]^d_GM11[w1[2]]^d_GM13[w1[3]];
    z[2]=d_GM13[w1[0]]^d_GM9[w1[1]]^d_GM14[w1[2]]^d_GM11[w1[3]];
    z[3]=d_GM11[w1[0]]^d_GM13[w1[1]]^d_GM9[w1[2]]^d_GM14[w1[3]];
    for(int j=0;j<4;j++) p[j]=d_ISBOX[z[j]]^k0[j];
}
__device__ uint8_t d_w5_observable(const uint8_t pt[16]) {
    uint8_t st[16];
    for(int b=0;b<16;b++) st[b]=pt[b]^d_RKS[0][b];
    #pragma unroll
    for(int r=1;r<=5;r++) {
        uint8_t y[16],z[16],w[16];
        for(int b=0;b<16;b++) y[b]=d_SBOX[st[b]];
        d_shift_rows(y,z);d_mix_columns(z,w);
        if(r==5) return w[12]^w[13];
        for(int b=0;b<16;b++) st[b]=w[b]^d_RKS[r][b];
    }
    return 0;
}
__device__ uint64_t d_splitmix(uint64_t &state) {
    uint64_t z=(state+=0x9e3779b97f4a7c15ULL);
    z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL;
    z=(z^(z>>27))*0x94d049bb13311e bULL;
    return z^(z>>31);
}

/* The kernel body is inserted below after an intentional compile-time typo check. */
'''
# Fix the constant separately so the generated source is deterministic.
program = program.replace("0x94d049bb13311e bULL", "0x94d049bb13311ebULL")
program += r'''
__device__ void d_rng_bytes(uint64_t &state,uint8_t *out,int n) {
    for(int i=0;i<n;i++) out[i]=(uint8_t)(d_splitmix(state)&0xff);
}

struct SelftestInput { uint8_t base_p[16],w1c[3]; };
__global__ void fullset_selftest_kernel(const SelftestInput input,uint8_t *fout) {
    int x=threadIdx.x;
    uint8_t k0[4]={d_RKS[0][12],d_RKS[0][1],d_RKS[0][6],d_RKS[0][11]};
    uint8_t w1[4]={(uint8_t)x,input.w1c[0],input.w1c[1],input.w1c[2]},pd[4],pt[16];
    memcpy(pt,input.base_p,16);
    d_invert_r1_col3(w1,k0,pd);
    pt[12]=pd[0];pt[1]=pd[1];pt[6]=pd[2];pt[11]=pd[3];
    uint8_t active=x^d_RKS[1][12];
    fout[active]=d_w5_observable(pt);
}

__global__ void fixedhit_search_kernel(HitResult *hit,uint64_t first_set,uint64_t seed) {
    if(hit->found) return;
    uint64_t set_index=first_set+blockIdx.x;
    uint64_t state=seed^(set_index+0x9e3779b97f4a7c15ULL);
    __shared__ uint8_t f[256];
    uint8_t base_p[16],w1c[3];
    d_rng_bytes(state,base_p,16);d_rng_bytes(state,w1c,3);
    int x=threadIdx.x;
    uint8_t k0[4]={d_RKS[0][12],d_RKS[0][1],d_RKS[0][6],d_RKS[0][11]};
    uint8_t w1[4]={(uint8_t)x,w1c[0],w1c[1],w1c[2]},pd[4],pt[16];
    memcpy(pt,base_p,16);
    d_invert_r1_col3(w1,k0,pd);
    pt[12]=pd[0];pt[1]=pd[1];pt[6]=pd[2];pt[11]=pd[3];
    uint8_t active=x^d_RKS[1][12];
    f[active]=d_w5_observable(pt);
    __syncthreads();
    int a=x;
    uint8_t f0=f[a];
    int ok=((f[a^5]^f0)&15)==0;
    const uint8_t target[5]={0,1,2,4,8};
    #pragma unroll
    for(int i=1;i<=4;i++) if((f[a^i]^f0)!=target[i]) ok=0;
    if(ok && atomicCAS(&hit->found,0,1)==0) {
        memcpy(hit->base_p,base_p,16);memcpy(hit->w1_const,w1c,3);
        hit->active_a=(uint8_t)a;
        hit->selected_w1=(uint8_t)a^d_RKS[1][12];
        hit->set_index=set_index;
        __threadfence();
    }
}

static void write_bytes(FILE *f,const uint8_t *p,int n) {
    for(int i=0;i<n;i++) fprintf(f,"0x%02x%s",p[i],i+1==n?"":",");
}
static void write_header(const char *path,const uint8_t mk[16],const HitResult &h) {
    FILE *f=fopen(path,"w");if(!f){perror(path);exit(1);}
    fprintf(f,"static const uint8_t FOUND_MK[16]={");write_bytes(f,mk,16);fprintf(f,"};\n");
    fprintf(f,"static const uint8_t FOUND_BASE_P[16]={");write_bytes(f,h.base_p,16);fprintf(f,"};\n");
    fprintf(f,"static const uint8_t FOUND_W1_CONST[3]={");write_bytes(f,h.w1_const,3);fprintf(f,"};\n");
    fprintf(f,"static const uint8_t FOUND_X0_TRANS=%d;\n",h.selected_w1);
    fprintf(f,"static const uint8_t FOUND_ACTIVE_A=%d;\n",h.active_a);
    fclose(f);
}

int main(void) {
    const int blocks=65536;
    const uint64_t max_batches=16384;
    const uint64_t seed=0x2026120807f10000ULL;
    init_aes_tables();
    uint8_t mk[16],rks[8][16];
    for(int i=0;i<16;i++) mk[i]=(uint8_t)(0x31+7*i);
    aes_key_expand(mk,4,7,rks);
    uint8_t gm9[256],gm11[256],gm13[256],gm14[256];
    for(int i=0;i<256;i++){gm9[i]=GM[9][i];gm11[i]=GM[11][i];gm13[i]=GM[13][i];gm14[i]=GM[14][i];}
    cudaSetDevice(0);
    cudaMemcpyToSymbol(d_SBOX,SBOX,256);cudaMemcpyToSymbol(d_ISBOX,ISBOX,256);
    cudaMemcpyToSymbol(d_GM9,gm9,256);cudaMemcpyToSymbol(d_GM11,gm11,256);
    cudaMemcpyToSymbol(d_GM13,gm13,256);cudaMemcpyToSymbol(d_GM14,gm14,256);
    cudaMemcpyToSymbol(d_RKS,rks,5*16);

    /* Independent host comparison on one complete delta-set. */
    uint8_t base_p[16],w1c[3];for(int i=0;i<16;i++)base_p[i]=0xa5^i;
    for(int i=0;i<3;i++)w1c[i]=0x5a+11*i;
    uint8_t *d_f;cudaMalloc(&d_f,256);
    SelftestInput selftest_input;
    memcpy(selftest_input.base_p,base_p,16);memcpy(selftest_input.w1c,w1c,3);
    fullset_selftest_kernel<<<1,256>>>(selftest_input,d_f);
    cudaError_t selftest_sync=cudaDeviceSynchronize();
    if(selftest_sync!=cudaSuccess){fprintf(stderr,"CUDA selftest sync: %s\n",cudaGetErrorString(selftest_sync));return 1;}
    uint8_t df[256];cudaMemcpy(df,d_f,256,cudaMemcpyDeviceToHost);
    uint8_t k0[4]={rks[0][12],rks[0][1],rks[0][6],rks[0][11]},hf[256];
    for(int x=0;x<256;x++){
        uint8_t w1[4]={(uint8_t)x,w1c[0],w1c[1],w1c[2]},pd[4],pt[16];
        memcpy(pt,base_p,16);invert_r1_col3(w1,k0,pd);
        pt[12]=pd[0];pt[1]=pd[1];pt[6]=pd[2];pt[11]=pd[3];
        hf[x^rks[1][12]]=host_w5_observable(pt,rks);
    }
    if(memcmp(df,hf,256)!=0){fprintf(stderr,"CUDA/CPU full-set selftest failed\n");return 1;}
    printf("CUDA/CPU full delta-set selftest: 256/256 identical\n");fflush(stdout);

    HitResult *d_hit,h{};cudaMalloc(&d_hit,sizeof(HitResult));
    cudaMemset(d_hit,0,sizeof(HitResult));
    double t0=omp_get_wtime();uint64_t next_set=0;
    for(uint64_t batch=0;batch<max_batches;batch++,next_set+=blocks){
        fixedhit_search_kernel<<<blocks,256>>>(d_hit,next_set,seed);
        cudaError_t search_sync=cudaDeviceSynchronize();
        if(search_sync!=cudaSuccess){fprintf(stderr,"CUDA search sync: %s\n",cudaGetErrorString(search_sync));return 4;}
        cudaMemcpy(&h,d_hit,sizeof(HitResult),cudaMemcpyDeviceToHost);
        if(h.found) break;
        if((batch&15)==15){
            double sec=omp_get_wtime()-t0;
            fprintf(stderr,"progress sets=%llu active=%llu elapsed=%.1fs sets/s=%.0f\n",
                (unsigned long long)next_set+blocks,
                (unsigned long long)(next_set+blocks)*256,sec,(next_set+blocks)/sec);
            fflush(stderr);
        }
    }
    if(!h.found){fprintf(stderr,"No hit within configured GPU budget\n");return 2;}
    /* Host re-verification of the selected fixed-target hit. */
    uint8_t f[256];
    for(int x=0;x<256;x++){
        uint8_t w1[4]={(uint8_t)x,h.w1_const[0],h.w1_const[1],h.w1_const[2]},pd[4],pt[16];
        memcpy(pt,h.base_p,16);invert_r1_col3(w1,k0,pd);
        pt[12]=pd[0];pt[1]=pd[1];pt[6]=pd[2];pt[11]=pd[3];
        f[x^rks[1][12]]=host_w5_observable(pt,rks);
    }
    int a=h.active_a,f0=f[a],ok=((f[a^5]^f0)&15)==0;
    const uint8_t target[5]={0,1,2,4,8};
    for(int i=1;i<=4;i++)if((f[a^i]^f0)!=target[i])ok=0;
    if(!ok){fprintf(stderr,"Host rejected GPU hit\n");return 3;}
    double sec=omp_get_wtime()-t0;
    printf("GPU hit verified independently on host: set=%llu active_a=%u elapsed=%.3fs\n",
           (unsigned long long)h.set_index,h.active_a,sec);
    printf("Search throughput: %.3f million active values/s\n",((double)(h.set_index+1)*256)/(sec*1e6));
    write_header("found_hit.inc",mk,h);
    printf("Wrote found_hit.inc\n");
    return 0;
}
'''
output = work / "gpu_fixedhit_search.cu"
output.write_text(prefix + program)
print(output)
