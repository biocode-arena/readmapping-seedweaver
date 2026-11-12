#include <algorithm>
#include <array>
#include <atomic>
#include <cassert>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <limits>
#include <numeric>
#include <sstream>
#include <string>
#include <vector>
#include <unordered_map>
#include <omp.h>
using namespace std;
static inline int basecode(char c) { return c=='A'?0:c=='C'?1:c=='G'?2:c=='T'?3:-1; }
static string revcomp(const string& s) { string r(s.size(),'N'); for(size_t i=0;i<s.size();++i) { int b=basecode(s[i]);r[s.size()-1-i]=b<0?'N':"TGCA"[b]; }return r; }
static double elapsed(chrono::steady_clock::time_point t) {return chrono::duration<double>(chrono::steady_clock::now()-t).count();}
struct Contig { string name; uint32_t start,len; };
struct Reference {
    string seq; vector<Contig> ctg; vector<uint32_t> starts; vector<uint64_t> packed;
    void load(const string& path) {
        ifstream f(path); if(!f)throw runtime_error("cannot open reference");
        string s; int id=-1;
        while(getline(f,s)) {
            if(s.empty())continue;
            if(s[0]=='>') {
                if(id>=0)ctg[id].len=seq.size()-ctg[id].start;
                seq.append(64,'N');
                string name=s.substr(1,s.find_first_of(" \t\r",1)-1);
                ctg.push_back({name,(uint32_t)seq.size(),0});starts.push_back(seq.size());id++;
            } else for(char c:s)if(c!='\r'&&c!=' '&&c!='\t')seq.push_back(c>='a'&&c<='z'?c-32:c);
        }
        if(id<0)throw runtime_error("reference has no contigs");
        ctg[id].len=seq.size()-ctg[id].start;seq.append(128,'N');
        packed.assign((seq.size()+31)/32+2,0);
        for(size_t i=0;i<seq.size();++i){int b=basecode(seq[i]); if(b>=0)packed[i/32]|=(uint64_t)b<<(2*(i%32));}
    }
    inline uint64_t word(uint32_t p)const {int sh=2*(p&31);return sh?(packed[p>>5]>>sh)|(packed[(p>>5)+1]<<(64-sh)):packed[p>>5];}
    inline int locate(int64_t p)const {auto it=upper_bound(starts.begin(),starts.end(),p); if(it==starts.begin())return -1;int c=int(it-starts.begin())-1;return p<(int64_t)ctg[c].start+ctg[c].len?c:-1;}
};
struct Index {
    static constexpr int K=13; static constexpr uint32_t SIZE=1u<<(2*K),MASK=SIZE-1;
    vector<uint32_t> offsets,positions;
    void build(const Reference& ref) {
        offsets.assign((size_t)SIZE+1,0);
        uint32_t code=0;int valid=0;
        for(size_t p=0;p<ref.seq.size();++p){int b=basecode(ref.seq[p]);if(b<0){valid=0;code=0;continue;}code=(code>>2)|((uint32_t)b<<(2*(K-1))); if(++valid>=K)offsets[code+1]++;}
        for(uint32_t i=1;i<=SIZE;++i)offsets[i]+=offsets[i-1];
        positions.resize(offsets[SIZE]);vector<uint32_t> curs(offsets.begin(),offsets.end()-1);
        code=0;valid=0;
        for(size_t p=0;p<ref.seq.size();++p){int b=basecode(ref.seq[p]);if(b<0){valid=0;code=0;continue;}code=(code>>2)|((uint32_t)b<<(2*(K-1)));if(++valid>=K)positions[curs[code]++]=p-K+1;}
    }
};
struct Read {string name,seq,qual;};
struct Input {Read a,b;};
struct Hit {int d,q;bool rev;};
struct Candidate {
    int pos=0,cid=-1,score=-100000,nm=0,end=0,mapq=0,seeds=0,span=0,ham=100000;bool rev=false;string cigar;int original_pos=0,band=16;bool deferred=false;
};
#include "shortsimd.hpp"
struct PairResult {string sam;int fragment=0;bool train=false;};
struct InsertModel {double mean=350,sd=85;bool learned=false;};
struct Mapper {
    const Reference& ref;const Index& index; string tech; InsertModel insert;
    Mapper(const Reference& r,const Index& x,string t):ref(r),index(x),tech(t){}
    void seed_hits(const string& s,bool rev,int k,int step,int max_bucket,int max_hits,vector<Hit>& hits)const {
        if((int)s.size()<k)return;
        uint64_t code=0,mask=(1ull<<(2*k))-1;int valid=0,last=-100;
        for(int i=0;i<(int)s.size();++i){int b=basecode(s[i]);if(b<0){valid=0;code=0;continue;}code=(code>>2)|((uint64_t)b<<(2*(k-1)));if(++valid<k)continue;
            int q=i-k+1;if(q-last<step && i!=(int)s.size()-1)continue;last=q;
            uint32_t key=code&Index::MASK,lo=index.offsets[key],hi=index.offsets[key+1];
            if(hi-lo>(uint32_t)max_bucket)continue;
            int n=0;
            for(uint32_t j=lo;j<hi;++j){uint32_t p=index.positions[j];if((ref.word(p)&mask)==code){hits.push_back({(int)p-q,q,rev});if(++n>=max_hits)break;}}
        }
    }
    vector<Candidate> candidates(const string& a,const string& rc,bool sensitive=false)const {
        vector<Hit> hits;hits.reserve(512);
        int k=sensitive?13:(a.size()<130?17:19),step=sensitive?4:(a.size()<130?5:6);
        seed_hits(a,false,k,step,4096,700,hits);seed_hits(rc,true,k,step,4096,700,hits);
        if(hits.empty()&&!sensitive){seed_hits(a,false,15,4,4096,700,hits);seed_hits(rc,true,15,4,4096,700,hits);k=15;}
        sort(hits.begin(),hits.end(),[](const Hit& a,const Hit& b){return a.rev!=b.rev?a.rev<b.rev:a.d<b.d;});
        vector<Candidate> out;
        for(size_t i=0;i<hits.size();) {
            size_t j=i;int minq=INT32_MAX,maxq=-1,bestd=hits[i].d,bestn=0,run=0,prev=INT32_MIN;uint64_t qs=0;
            while(j<hits.size()&&hits[j].rev==hits[i].rev&&hits[j].d-hits[i].d<=6){auto& h=hits[j];minq=min(minq,h.q);maxq=max(maxq,h.q);qs|=1ull<<min(63,h.q/3);
                if(h.d!=prev){run=0;prev=h.d;}if(++run>bestn){bestn=run;bestd=h.d;}++j;}
            Candidate c;c.pos=bestd;c.rev=hits[i].rev;c.seeds=__builtin_popcountll(qs);c.span=maxq-minq+k;c.cid=ref.locate((int64_t)hits[i].d+hits[i].q);
            if(c.cid>=0)out.push_back(c);
            i=j;
        }
        sort(out.begin(),out.end(),[](const Candidate& a,const Candidate& b){int as=a.seeds*8+a.span/4,bs=b.seeds*8+b.span/4;return as!=bs?as>bs:a.pos<b.pos;});
        if(out.size()>1024)out.resize(1024);
        return out;
    }
    int hamming(const string& q,int p,int cid,const vector<uint64_t>& bits)const {
        int n=q.size();if(p<(int)ref.ctg[cid].start || (int64_t)p+n>ref.ctg[cid].start+ref.ctg[cid].len)return n;
        int dist=0;
        for(int i=0;i<n;i+=32){uint64_t d=bits[i/32]^ref.word(p+i);d=(d|(d>>1))&0x5555555555555555ull;int m=min(32,n-i);if(m<32)d&=(1ull<<(2*m))-1;dist+=__builtin_popcountll(d);}
        return dist;
    }
    static vector<uint64_t> pack_read(const string& s) {vector<uint64_t> v((s.size()+31)/32);for(size_t i=0;i<s.size();++i){int b=basecode(s[i]);v[i/32]|=(uint64_t)max(0,b)<<(2*(i%32));}return v;}
    static string cigar_ops(vector<char>& ops,int prefix,int suffix) {
        string c;if(prefix)c=to_string(prefix)+"S";reverse(ops.begin(),ops.end());
        for(size_t i=0;i<ops.size();){size_t j=i+1;while(j<ops.size()&&ops[j]==ops[i])++j;c+=to_string(j-i);c+=ops[i];i=j;}
        if(suffix)c+=to_string(suffix)+"S";
        return c;
    }
    static inline int mismatch_cost(const string* qual,int i) {if(!qual||qual->empty())return 4;int v=(*qual)[i]-33;return v<15?2:v<25?3:4;}
    Candidate align(const string& q,Candidate c,int band=16,const string* qual=nullptr)const {
        int n=q.size(),left=ref.ctg[c.cid].start,right=left+ref.ctg[c.cid].len;
        if(c.ham<=max(2,n/40)&&c.pos>=left&&c.pos+n<=right) {
            int sum=0,best=0,start=0,bi=0,bj=0;
            for(int i=0;i<n;++i){sum+=(q[i]==ref.seq[c.pos+i]&&q[i]!='N')?2:-mismatch_cost(qual,i);if(sum>best){best=sum;bi=start;bj=i+1;}if(sum<0){sum=0;start=i+1;}}
            c.score=best;c.nm=0;for(int i=bi;i<bj;++i)c.nm+=(q[i]!=ref.seq[c.pos+i]||q[i]=='N');
            c.pos+=bi;c.end=c.pos+(bj-bi);c.cigar=(bi?to_string(bi)+"S":"")+to_string(bj-bi)+"M"+(bj<n?to_string(n-bj)+"S":"");return c;
        }
        const int NEG=-30000;int W=2*band+1;
        vector<int> hp(W+2,0),hc(W+2,NEG),fp(W+2,NEG),fc(W+2,NEG);
        vector<uint8_t> trace((n+1)*W,0);
        int best=0,bi=0,bt=0;
        hp[0]=hp[W+1]=NEG;
        for(int i=1;i<=n;++i) {
            hc[0]=hc[W+1]=fc[0]=fc[W+1]=NEG;int e=NEG;
            for(int t=0;t<W;++t){int j=c.pos+i+t-band;
                if(j<=left||j>right){hc[t+1]=j<=left?0:NEG;fc[t+1]=NEG;trace[i*W+t]=3;e=NEG;continue;}
                int eo=hc[t]-6,ee=e-1;e=max(eo,ee);
                int fo=hp[t+2]-6,fe=fp[t+2]-1;int f=max(fo,fe);fc[t+1]=f;
                int d=hp[t+1]+((q[i-1]==ref.seq[j-1]&&q[i-1]!='N')?2:-mismatch_cost(qual,i-1)),h=0;uint8_t z=3;
                if(d>h){h=d;z=0;}if(e>h){h=e;z=1;}if(f>h){h=f;z=2;}
                z|=(ee>eo?4:0)|(fe>fo?8:0);trace[i*W+t]=z;hc[t+1]=h;
                if(h>best){best=h;bi=i;bt=t;}
            }
            swap(hp,hc);swap(fp,fc);
        }
        int i=bi,t=bt,state=0,j=c.pos+i+t-band,qe=bi,re=j,nm=0;vector<char> ops;ops.reserve(n+band*2);
        while(i>0&&t>=0&&t<W){uint8_t z=trace[i*W+t];int dir=z&3;if(state==0){if(dir==3)break;if(dir==1){state=1;continue;}if(dir==2){state=2;continue;}ops.push_back('M');nm+=(q[i-1]!=ref.seq[j-1]||q[i-1]=='N');--i;--j;}
            else if(state==1){ops.push_back('D');++nm;state=(z&4)?1:0;--j;--t;}
            else {ops.push_back('I');++nm;state=(z&8)?2:0;--i;++t;}}
        c.pos=j;c.end=re;c.score=best;c.nm=nm;c.cigar=ops.empty()?"*":cigar_ops(ops,i,n-qe);return c;
    }
    void add_candidate(vector<Candidate>& v,Candidate c,int n)const {
        if(c.score<max(24,(int)(n*.72))||c.end<=c.pos||c.cigar=="*")return;
        for(auto& x:v)if(x.cid==c.cid&&x.rev==c.rev&&abs(x.pos-c.pos)<max(8,n/5)){if(c.score>x.score)x=move(c);return;}
        v.push_back(move(c));
    }
    vector<Candidate> map_short(const string& a,const string& rc,const string& aq="",const string& rq="")const {
        auto raw=candidates(a,rc);auto pa=pack_read(a),pr=pack_read(rc);int minham=a.size();
        for(auto& c:raw){c.ham=hamming(c.rev?rc:a,c.pos,c.cid,c.rev?pr:pa);minham=min(minham,c.ham);}
        struct Cached {int origin,window;Candidate result;};vector<Cached> cache;unordered_map<uint64_t,int> cache_index;
        bool use_cache=raw.size()>8;if(use_cache){cache.reserve(64);cache_index.reserve(128);}
        auto compute=[&](Candidate c,int band) {
            int begin=c.pos-band,len=a.size()+2*band;bool cacheable=use_cache&&begin>=(int)ref.ctg[c.cid].start&&begin+len<=(int)(ref.ctg[c.cid].start+ref.ctg[c.cid].len);uint64_t h=0;
            if(cacheable){h=1469598103934665603ull^(uint64_t)(band*2+c.rev);for(int i=0;i<len;i+=32){uint64_t word=ref.word(begin+i);int rem=min(32,len-i);if(rem<32)word&=(1ull<<(2*rem))-1;h=(h^word)*1099511628211ull;}
                auto it=cache_index.find(h);if(it!=cache_index.end()){auto& old=cache[it->second];if(!memcmp(ref.seq.data()+begin,ref.seq.data()+old.window,len)){Candidate hit=old.result;int delta=c.pos-old.origin;hit.pos+=delta;hit.end+=delta;hit.original_pos+=delta;hit.cid=c.cid;hit.rev=c.rev;hit.seeds=c.seeds;hit.span=c.span;return hit;}}}
            Candidate result;bool interior=begin>=(int)ref.ctg[c.cid].start&&begin+len<=(int)(ref.ctg[c.cid].start+ref.ctg[c.cid].len);
            ShortLocation location;if(raw.size()>3&&interior&&c.ham>max(2,(int)a.size()/40))location=fast_affine_location(ref,c.rev?rc:a,c.rev?&rq:&aq,c.pos,band);
            if(location.score!=INT32_MAX){result=c;result.original_pos=c.pos;result.band=band;result.pos=location.start;result.end=location.end;result.score=location.score;result.deferred=true;}else result=align(c.rev?rc:a,c,band,c.rev?&rq:&aq);if(cacheable){cache_index[h]=cache.size();cache.push_back({c.pos,begin,result});}return result;
        };
        vector<Candidate> out;int trials=0;int maxseed=raw.empty()?0:raw[0].seeds;
        for(int i=0;i<(int)raw.size();++i){auto& c=raw[i];if(c.seeds*3<maxseed&&c.ham>minham+3)continue;
            add_candidate(out,compute(c,16),a.size());if(++trials>=512)break;}
        auto order=[](const Candidate&a,const Candidate&b){return a.score!=b.score?a.score>b.score:a.pos<b.pos;};sort(out.begin(),out.end(),order);
        if(out.empty()||out[0].score<(int)(a.size()*1.45)||out[0].seeds<2) {
            auto extra=candidates(a,rc,true);int nt=0;
            for(auto& c:extra){bool near=false;for(auto& d:out)if(d.rev==c.rev&&abs(d.pos-c.pos)<8)near=true;if(near)continue;
                c.ham=hamming(c.rev?rc:a,c.pos,c.cid,c.rev?pr:pa);add_candidate(out,compute(c,24),a.size());if(++nt>=32)break;}
            sort(out.begin(),out.end(),order);
        }
        if(!out.empty()){size_t keep=0;while(keep<out.size()&&keep<512&&out[keep].score>=out[0].score-30)++keep;out.resize(keep);}return out;
    }
    bool proper(const Candidate&a,const Candidate&b,int& length)const {
        if(a.cid!=b.cid||a.rev==b.rev)return false;
        if((!a.rev&&a.pos>b.pos+10)||(!b.rev&&b.pos>a.pos+10))return false;
        length=max(a.end,b.end)-min(a.pos,b.pos);
        return length>=max(30.,insert.mean-6*insert.sd)&&length<=insert.mean+6*insert.sd;
    }
    double pair_score(const Candidate&a,const Candidate&b)const {int len=0;if(!proper(a,b,len))return -1e9;double z=(len-insert.mean)/insert.sd;return a.score+b.score+24-min(36.,.75*z*z);}
    struct PairHit {double score;int a,b;};
    vector<PairHit> join_pairs(const vector<Candidate>& a,const vector<Candidate>& b)const {
        vector<PairHit> hits;if(a.empty()||b.empty())return hits;vector<int> order(b.size());iota(order.begin(),order.end(),0);sort(order.begin(),order.end(),[&](int i,int j){return b[i].pos<b[j].pos;});int range=(int)ceil(insert.mean+6*insert.sd);
        for(int i=0;i<(int)a.size();++i){auto lo=lower_bound(order.begin(),order.end(),a[i].pos-range,[&](int j,int p){return b[j].pos<p;});
            for(;lo!=order.end()&&b[*lo].pos<=a[i].pos+range;++lo){int j=*lo;double score=pair_score(a[i],b[j]);if(score>-1e8)hits.push_back({score,i,j});}}
        return hits;
    }
    void rescue(const string& a,const string& rc,const vector<Candidate>& anchors,vector<Candidate>& target,const string& aq="",const string& rq="")const {
        int tries=0,n=a.size();
        for(auto& anchor:anchors){if(++tries>4)break;if(anchor.score<40)continue;
            bool rev=!anchor.rev;const string&q=rev?rc:a;auto bits=pack_read(q);
            int cl=ref.ctg[anchor.cid].start,cr=cl+ref.ctg[anchor.cid].len;
            int lo,hi;
            if(anchor.rev){lo=anchor.end-(insert.mean+6*insert.sd);hi=anchor.end-max((double)n,insert.mean-6*insert.sd);}
            else {lo=anchor.pos+max((double)n,insert.mean-6*insert.sd)-n;hi=anchor.pos+insert.mean+6*insert.sd-n;}
            lo=max(lo,cl);hi=min(hi,cr-n);if(hi<lo)continue;
            struct Mini {uint32_t code;int q;};vector<Mini> seeds;
            int k=9;uint32_t mask=(1u<<(2*k))-1,code=0;int valid=0;
            for(int i=0;i<n;++i){int b=basecode(q[i]);if(b<0){valid=0;code=0;continue;}code=(code>>2)|((uint32_t)b<<(2*(k-1)));if(++valid>=k&&(i-k+1)%4==0)seeds.push_back({code,i-k+1});}
            sort(seeds.begin(),seeds.end(),[](auto&a,auto&b){return a.code<b.code;});vector<int> votes(hi-lo+1,0);
            for(int p=lo;p<=min(cr-k,hi+n-k);++p){uint32_t word=ref.word(p)&mask;auto it=lower_bound(seeds.begin(),seeds.end(),word,[](const Mini&a,uint32_t x){return a.code<x;});
                for(;it!=seeds.end()&&it->code==word;++it){int d=p-it->q;if(d>=lo&&d<=hi)votes[d-lo]++;}}
            vector<pair<int,int>> tops;
            for(int d=0;d<(int)votes.size();++d)if(votes[d]){int v=votes[d];for(int z=max(0,d-3);z<=min((int)votes.size()-1,d+3);++z)if(z!=d)v+=votes[z];tops.push_back({v,d+lo});}
            sort(tops.begin(),tops.end(),greater<pair<int,int>>());int aligned=0;vector<int> done;
            for(auto [v,p]:tops){bool near=false;for(int d:done)if(abs(d-p)<9)near=true;for(auto&c:target)if(c.rev==rev&&abs(c.pos-p)<9)near=true;if(near)continue;done.push_back(p);
                Candidate c;c.pos=p;c.cid=anchor.cid;c.rev=rev;c.seeds=v;c.ham=hamming(q,p,c.cid,bits);add_candidate(target,align(q,c,20,rev?&rq:&aq),n);if(++aligned>=3)break;}
        }
        sort(target.begin(),target.end(),[](const Candidate&a,const Candidate&b){return a.score>b.score;});if(target.size()>512)target.resize(512);
    }
    int confidence(const Candidate& c,int second,int n)const {
        int diff=max(0,c.score-second);double fit=min(1.,max(.15,(double)c.score/(2*n)));
        int q=min(60,(int)(diff*2.5*fit));if(c.score<n)q=min(q,12);return q;
    }
    string sam(const Read&r,const Candidate* c,const Candidate* mate,int which,bool pp,int mapq)const {
        int flag=which?(1+(which==1?64:128)):0;
        if(!c)flag|=4;else if(c->rev)flag|=16;
        if(which){if(!mate)flag|=8;else if(mate->rev)flag|=32;if(pp)flag|=2;}
        string s=r.name+"\t"+to_string(flag)+"\t"+(c?ref.ctg[c->cid].name:"*")+"\t"+to_string(c?c->pos-ref.ctg[c->cid].start+1:0)+"\t"+to_string(c?mapq:0)+"\t"+(c?c->cigar:"*");
        int tlen=0;if(c&&mate&&c->cid==mate->cid){tlen=max(c->end,mate->end)-min(c->pos,mate->pos);if(c->pos>mate->pos||(c->pos==mate->pos&&which==2))tlen=-tlen;}
        s+="\t"+(mate?(c&&c->cid==mate->cid?string("="):ref.ctg[mate->cid].name):string("*"))+"\t"+to_string(mate?mate->pos-ref.ctg[mate->cid].start+1:0)+"\t"+to_string(tlen)+"\t*\t*";
        if(c)s+="\tAS:i:"+to_string(c->score)+"\tNM:i:"+to_string(c->nm);
        s+='\n';return s;
    }
    PairResult map_pair(const Input& in)const {
        string ar=revcomp(in.a.seq),br=revcomp(in.b.seq),aqr(in.a.qual.rbegin(),in.a.qual.rend()),bqr(in.b.qual.rbegin(),in.b.qual.rend());auto a=map_short(in.a.seq,ar,in.a.qual,aqr),b=map_short(in.b.seq,br,in.b.qual,bqr);
        double best=-1e9;int ia=-1,ib=-1;auto pairs=join_pairs(a,b);
        auto choose=[&]() {best=-1e9;ia=ib=-1;for(auto h:pairs)if(h.score>best||(h.score==best&&(h.a<ia||(h.a==ia&&h.b<ib)))){best=h.score;ia=h.a;ib=h.b;}};choose();
        bool need=ia<0||a[ia].score<(int)in.a.seq.size()*1.4||b[ib].score<(int)in.b.seq.size()*1.4||a[ia].score<a[0].score||b[ib].score<b[0].score;
        if(need){if(!a.empty())rescue(in.b.seq,br,a,b,in.b.qual,bqr);if(!b.empty())rescue(in.a.seq,ar,b,a,in.a.qual,aqr);pairs=join_pairs(a,b);choose();}
        bool pp=ia>=0&&best>=((a.empty()?0:a[0].score)+(b.empty()?0:b[0].score));
        if(!pp){ia=a.empty()?-1:0;ib=b.empty()?-1:0;}
        int qa=0,qb=0;
        if(pp){double sa=-1e9,sb=-1e9;
            for(auto h:pairs){if(h.a!=ia)sa=max(sa,h.score);if(h.b!=ib)sb=max(sb,h.score);}
            sa=max(sa,(double)(a.size()>1?(ia==0?a[1].score:a[0].score):0)+(b.empty()?0:b[0].score));
            sb=max(sb,(double)(b.size()>1?(ib==0?b[1].score:b[0].score):0)+(a.empty()?0:a[0].score));
            qa=confidence(a[ia],a[ia].score-(int)max(0.,best-sa),in.a.seq.size());qb=confidence(b[ib],b[ib].score-(int)max(0.,best-sb),in.b.seq.size());
        }else {if(ia>=0)qa=confidence(a[ia],a.size()>1?a[1].score:0,in.a.seq.size());if(ib>=0)qb=confidence(b[ib],b.size()>1?b[1].score:0,in.b.seq.size());}
        if(ia>=0&&a[ia].deferred){Candidate c=a[ia];c.pos=c.original_pos;c.ham=100000;c.deferred=false;a[ia]=align(c.rev?ar:in.a.seq,c,c.band,c.rev?&aqr:&in.a.qual);}
        if(ib>=0&&b[ib].deferred){Candidate c=b[ib];c.pos=c.original_pos;c.ham=100000;c.deferred=false;b[ib]=align(c.rev?br:in.b.seq,c,c.band,c.rev?&bqr:&in.b.qual);}
        const Candidate* ca=ia<0?nullptr:&a[ia];const Candidate* cb=ib<0?nullptr:&b[ib];PairResult out;
        out.sam=sam(in.a,ca,cb,1,pp,qa)+sam(in.b,cb,ca,2,pp,qb);
        if(ca&&cb&&ca->cid==cb->cid&&ca->rev!=cb->rev&&((!ca->rev&&ca->pos<=cb->pos)||(!cb->rev&&cb->pos<=ca->pos))){int len=max(ca->end,cb->end)-min(ca->pos,cb->pos);out.fragment=len;out.train=qa>=30&&qb>=30&&len<=5000;}return out;
    }
    string map_long(const Read& read)const;
};
#include "longread.hpp"
static bool read_input(Input& in,bool paired) {
    uint32_t h[4];size_t got=fread(h,1,16,stdin);if(!got)return false;if(got!=16)throw runtime_error("truncated read stream");
    if(h[0]>100000||h[2]>100000||h[1]>10000000||h[3]>10000000)throw runtime_error("invalid read stream lengths");
    in.a.name.resize(h[0]);in.a.seq.resize(h[1]);in.b.name.resize(h[2]);in.b.seq.resize(h[3]);if(paired){in.a.qual.resize(h[1]);in.b.qual.resize(h[3]);}
    if(fread(in.a.name.data(),1,h[0],stdin)!=h[0]||fread(in.a.seq.data(),1,h[1],stdin)!=h[1]||(paired&&fread(in.a.qual.data(),1,h[1],stdin)!=h[1])||fread(in.b.name.data(),1,h[2],stdin)!=h[2]||fread(in.b.seq.data(),1,h[3],stdin)!=h[3]||(paired&&fread(in.b.qual.data(),1,h[3],stdin)!=h[3]))throw runtime_error("truncated read stream");
    return true;
}
int main(int argc,char**argv) {
    try {
        if(argc!=5){cerr<<"internal usage: map reference output technology workers\n";return 2;}auto start=chrono::steady_clock::now();
        int workers=max(1,atoi(argv[4]));omp_set_num_threads(workers);Reference ref;ref.load(argv[1]);cerr<<"reference "<<ref.seq.size()<<" bases, "<<ref.ctg.size()<<" contigs\n";
        Index index;index.build(ref);cerr<<"index "<<index.positions.size()<<" seeds in "<<elapsed(start)<<" s\n";
        FILE* out=fopen(argv[2],"w");if(!out)throw runtime_error("cannot open SAM output");setvbuf(out,nullptr,_IOFBF,4*1024*1024);setvbuf(stdin,nullptr,_IOFBF,1024*1024);
        fprintf(out,"@HD\tVN:1.6\tSO:unsorted\n");for(auto& c:ref.ctg)fprintf(out,"@SQ\tSN:%s\tLN:%u\n",c.name.c_str(),c.len);
        fprintf(out,"@PG\tID:seedweaver\tPN:seedweaver\tVN:1.0\n");Mapper mapper(ref,index,argv[3]);uint64_t count=0;bool first=true;vector<int> fragments;
        while(true){int batch=mapper.tech=="illumina"?(first?2048:8192):128;vector<Input> reads;reads.reserve(batch);
            for(int i=0;i<batch;++i){Input in;if(!read_input(in,mapper.tech=="illumina"))break;reads.push_back(move(in));}if(reads.empty())break;
            vector<PairResult> results(reads.size());int chunk=mapper.tech=="illumina"?32:1;
            #pragma omp parallel for schedule(dynamic,chunk)
            for(int i=0;i<(int)reads.size();++i){if(mapper.tech=="illumina")results[i]=mapper.map_pair(reads[i]);else results[i].sam=mapper.map_long(reads[i].a);}
            if(first)for(auto& r:results)if(r.train)fragments.push_back(r.fragment);
            if(first&&fragments.size()>=32){sort(fragments.begin(),fragments.end());double med=fragments[fragments.size()/2];vector<int> deviations;for(int x:fragments)deviations.push_back(abs(x-(int)med));sort(deviations.begin(),deviations.end());mapper.insert.mean=med;mapper.insert.sd=max(20.,deviations[deviations.size()/2]*1.4826);mapper.insert.learned=true;cerr<<"fragment median "<<med<<", robust sd "<<mapper.insert.sd<<" from "<<fragments.size()<<" pairs\n";}
            if(first&&mapper.insert.learned){
                #pragma omp parallel for schedule(dynamic,32)
                for(int i=0;i<(int)reads.size();++i)results[i]=mapper.map_pair(reads[i]);
            }
            for(auto& r:results)fwrite(r.sam.data(),1,r.sam.size(),out);
            first=false;count+=reads.size();if(count%65536<reads.size())cerr<<"mapped "<<count<<" "<<(mapper.tech=="illumina"?"pairs":"reads")<<" in "<<elapsed(start)<<" s\n";
        }
        if(fclose(out))throw runtime_error("failed to finish SAM output");
        cerr<<"finished "<<count<<" in "<<elapsed(start)<<" s\n";return 0;
    }catch(const exception& e){cerr<<"mapper: "<<e.what()<<"\n";return 1;}
}
