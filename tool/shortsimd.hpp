// Anti-diagonal affine local alignment computes scores and intervals; traceback
// is deferred until a primary placement is chosen. All cells on an anti-diagonal are
// independent, and their query bases run backwards while reference bases run
// forwards, permitting contiguous SIMD loads.
struct ShortLocation {int score=INT32_MAX,start=0,end=0;};
#if defined(__AVX2__)
#include <immintrin.h>
static ShortLocation fast_affine_location(const Reference& ref,const string& q,const string* qual,int pos,int band) {
    const int n=q.size();if(n+2*band>=256||band>24||pos<band||pos+n+band+32>=(int)ref.seq.size())return {};
    alignas(32) int16_t h[3][64]{};alignas(32) int16_t e[2][64],f[2][64];
    alignas(32) int16_t ho[3][64]{},eo[2][64]{},fo[2][64]{};
    for(int i=0;i<2;++i)for(int j=0;j<64;++j)e[i][j]=f[i][j]=-10000;
    alignas(32) char qr[640]{};alignas(32) int16_t penalties[640];
    fill(penalties,penalties+640,4);
    for(int i=0;i<n;++i){qr[32+i]=q[n-1-i];if(qual&&!qual->empty()){int v=(*qual)[n-1-i]-33;penalties[32+i]=v<15?2:v<25?3:4;}}
    const __m256i zero=_mm256_setzero_si256(),two=_mm256_set1_epi16(2),one=_mm256_set1_epi16(1),six=_mm256_set1_epi16(6),neg=_mm256_set1_epi16(-10000);
    const __m256i lanes=_mm256_setr_epi16(0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15),n1=_mm256_set1_epi16(n+1);
    __m256i best=zero,beststart=zero,bestend=_mm256_set1_epi16(-1);const __m256i bias=_mm256_set1_epi16(-32768);int old=0,older=1,cur=2,prev=0,next=1;
    for(int d=2-band;d<=2*n+band;++d){int phase=(d+band)&1,tlow=-band+phase,count=(2*band-phase)/2+1,istart=(d-tlow)/2;
        int leftoff=phase?0:-1,upoff=phase?1:0,rstart=pos+(d+tlow)/2-1;
        for(int u=0;u<count;u+=16){int off=16+u;
            __m256i hpLeft=_mm256_loadu_si256((__m256i*)(h[old]+off+leftoff));
            __m256i hpUp=_mm256_loadu_si256((__m256i*)(h[old]+off+upoff));
            __m256i eopen=_mm256_sub_epi16(hpLeft,six),eextend=_mm256_sub_epi16(_mm256_loadu_si256((__m256i*)(e[prev]+off+leftoff)),one);
            __m256i fopen=_mm256_sub_epi16(hpUp,six),fextend=_mm256_sub_epi16(_mm256_loadu_si256((__m256i*)(f[prev]+off+upoff)),one);
            __m256i ec=_mm256_max_epi16(eopen,eextend),fc=_mm256_max_epi16(fopen,fextend);
            __m256i eco=_mm256_blendv_epi8(_mm256_loadu_si256((__m256i*)(ho[old]+off+leftoff)),_mm256_loadu_si256((__m256i*)(eo[prev]+off+leftoff)),_mm256_cmpgt_epi16(eextend,eopen));
            __m256i fco=_mm256_blendv_epi8(_mm256_loadu_si256((__m256i*)(ho[old]+off+upoff)),_mm256_loadu_si256((__m256i*)(fo[prev]+off+upoff)),_mm256_cmpgt_epi16(fextend,fopen));
            __m128i qb=_mm_loadu_si128((const __m128i*)(qr+32+n-istart+u)),rb=_mm_loadu_si128((const __m128i*)(ref.seq.data()+rstart+u));
            __m128i eq8=_mm_andnot_si128(_mm_cmpeq_epi8(qb,_mm_set1_epi8('N')),_mm_cmpeq_epi8(qb,rb));
            __m256i eq=_mm256_cvtepi8_epi16(eq8),pen=_mm256_loadu_si256((__m256i*)(penalties+32+n-istart+u));
            __m256i sub=_mm256_blendv_epi8(_mm256_sub_epi16(zero,pen),two,eq);
            __m256i uv=_mm256_add_epi16(lanes,_mm256_set1_epi16(u)),iv=_mm256_sub_epi16(_mm256_set1_epi16(istart),uv),jv=_mm256_add_epi16(_mm256_set1_epi16((d+tlow)/2),uv);
            __m256i diag=_mm256_loadu_si256((__m256i*)(h[older]+off));
            __m256i hc=_mm256_max_epi16(zero,_mm256_add_epi16(diag,sub));
            __m256i origin=_mm256_blendv_epi8(_mm256_sub_epi16(jv,one),_mm256_loadu_si256((__m256i*)(ho[older]+off)),_mm256_cmpgt_epi16(diag,zero));
            origin=_mm256_blendv_epi8(origin,eco,_mm256_cmpgt_epi16(ec,hc));hc=_mm256_max_epi16(hc,ec);
            origin=_mm256_blendv_epi8(origin,fco,_mm256_cmpgt_epi16(fc,hc));hc=_mm256_max_epi16(hc,fc);
            __m256i valid=_mm256_and_si256(_mm256_cmpgt_epi16(iv,zero),_mm256_and_si256(_mm256_cmpgt_epi16(n1,iv),_mm256_cmpgt_epi16(_mm256_set1_epi16(count),uv)));
            hc=_mm256_and_si256(hc,valid);ec=_mm256_blendv_epi8(neg,ec,valid);fc=_mm256_blendv_epi8(neg,fc,valid);
            _mm256_storeu_si256((__m256i*)(h[cur]+off),hc);_mm256_storeu_si256((__m256i*)(e[next]+off),ec);_mm256_storeu_si256((__m256i*)(f[next]+off),fc);
            _mm256_storeu_si256((__m256i*)(ho[cur]+off),origin);_mm256_storeu_si256((__m256i*)(eo[next]+off),eco);_mm256_storeu_si256((__m256i*)(fo[next]+off),fco);
            __m256i tag=_mm256_or_si256(_mm256_slli_epi16(iv,8),_mm256_add_epi16(jv,_mm256_set1_epi16(band)));
            __m256i earlier=_mm256_cmpgt_epi16(_mm256_xor_si256(bestend,bias),_mm256_xor_si256(tag,bias));
            __m256i win=_mm256_or_si256(_mm256_cmpgt_epi16(hc,best),_mm256_and_si256(_mm256_cmpeq_epi16(hc,best),_mm256_and_si256(_mm256_cmpgt_epi16(hc,zero),earlier)));
            best=_mm256_blendv_epi8(best,hc,win);beststart=_mm256_blendv_epi8(beststart,origin,win);bestend=_mm256_blendv_epi8(bestend,tag,win);
        }
        h[cur][16+count]=0;e[next][16+count]=f[next][16+count]=-10000;
        int temp=older;older=old;old=cur;cur=temp;swap(prev,next);
    }
    alignas(32) int16_t scores[16],starts[16];alignas(32) uint16_t ends[16];
    _mm256_store_si256((__m256i*)scores,best);_mm256_store_si256((__m256i*)starts,beststart);_mm256_store_si256((__m256i*)ends,bestend);
    int top=0;for(int i=1;i<16;++i)if(scores[i]>scores[top]||(scores[i]==scores[top]&&ends[i]<ends[top]))top=i;
    if(!scores[top])return {0,pos,pos};
    return {scores[top],pos+starts[top],pos+(ends[top]&255)-band};
}
#else
static ShortLocation fast_affine_location(const Reference&,const string&,const string*,int,int) {return {};}
#endif
