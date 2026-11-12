// Long-read chaining and anchored affine-gap alignment, written for this tool.
struct CigarBuilder {
    vector<pair<int,char>> runs;
    void add(int n,char c) {if(n<=0)return;if(!runs.empty()&&runs.back().second==c)runs.back().first+=n;else runs.push_back({n,c});}
    void add(const vector<char>& ops) {for(char c:ops)add(1,c);}
    string str()const {string s;s.reserve(runs.size()*5);for(auto p:runs){s+=to_string(p.first);s+=p.second;}return s;}
};
struct GapAlignment {vector<char> ops;int score=0,nm=0,q=0,r=0;};
// Global alignment between exact anchors, or anchored extension at a read end.
// The diagonal band expands with the net length difference for global gaps.
static GapAlignment align_gap(const string& q,const string& r,bool extension=false) {
    int n=q.size(),m=r.size();GapAlignment out;
    if(!n||!m){if(extension)return out;out.q=n;out.r=m;out.nm=n+m;out.score=n+m?-5-n-m:0;out.ops.assign(n+m,n?'I':'D');return out;}
    if(n==m&&q==r&&q.find('N')==string::npos){out.q=n;out.r=m;out.score=n*2;out.ops.assign(n,'M');return out;}
    int band=extension?max(24,min(160,n/12+16)):max(16,abs(n-m)+12);
    // Large unseeded blocks use a band around the straight line between anchors.
    bool sloped=!extension&&(band>256||(int64_t)(n+1)*(2*band+1)>12000000);
    if(sloped)band=max(64,min(256,(int)(sqrt((double)max(n,m))*2)));
    int W=2*band+1,NEG=-100000000;
    vector<int> centers(n+1);for(int i=0;i<=n;++i)centers[i]=sloped?(int)((int64_t)i*m/n):i;
    vector<int> hp(W+2,NEG),hc(W+2,NEG),fp(W+2,NEG),fc(W+2,NEG);
    vector<uint8_t> trace((size_t)(n+1)*W,3);
    for(int j=0;j<=min(m,band);++j){hp[j+band+1]=j?-5-j:0;if(j)trace[j+band]=1|(j>1?4:0);}
    int best=0,bi=0,bj=0;
    for(int i=1;i<=n;++i){fill(hc.begin(),hc.end(),NEG);fill(fc.begin(),fc.end(),NEG);int e=NEG;
        int shift=centers[i]-centers[i-1];
        for(int t=0;t<W;++t){int j=centers[i]+t-band;if(j<0||j>m){e=NEG;continue;}
            int po=t+shift+1, pd=po-1;
            int eo=hc[t]-6,ee=e-1;e=max(eo,ee);
            int fo=po>=1&&po<=W?hp[po]-6:NEG,fe=po>=1&&po<=W?fp[po]-1:NEG;int f=max(fo,fe);fc[t+1]=f;
            int d=(j>0&&pd>=1&&pd<=W)?hp[pd]+((q[i-1]==r[j-1]&&q[i-1]!='N')?2:-4):NEG;
            int h=d;uint8_t z=0;if(e>h){h=e;z=1;}if(f>h){h=f;z=2;}z|=(ee>eo?4:0)|(fe>fo?8:0);trace[(size_t)i*W+t]=z;hc[t+1]=h;
            if(extension&&h>best){best=h;bi=i;bj=j;}
        }swap(hp,hc);swap(fp,fc);
    }
    if(!extension){bi=n;bj=m;int t=m-centers[n]+band;best=t>=0&&t<W?hp[t+1]:NEG;}
    int i=bi,j=bj,state=0;out.q=bi;out.r=bj;out.score=best;out.ops.reserve(bi+bj);
    while(i>0||j>0){int t=j-centers[i]+band;if(t<0||t>=W)break;uint8_t z=trace[(size_t)i*W+t];
        if(!i){out.ops.push_back('D');out.nm++;j--;continue;}if(!j){out.ops.push_back('I');out.nm++;i--;continue;}
        if(state==0){int d=z&3;if(d==3)break;if(d==1){state=1;continue;}if(d==2){state=2;continue;}out.ops.push_back('M');out.nm+=(q[i-1]!=r[j-1]||q[i-1]=='N');--i;--j;}
        else if(state==1){out.ops.push_back('D');++out.nm;state=(z&4)?1:0;--j;}
        else {out.ops.push_back('I');++out.nm;state=(z&8)?2:0;--i;}}
    // A path touching a truncated band is still connected with explicit gaps.
    while(i>0){out.ops.push_back('I');out.nm++;--i;}while(j>0){out.ops.push_back('D');out.nm++;--j;}
    reverse(out.ops.begin(),out.ops.end());return out;
}
struct LongAnchor {int q,r,cid;bool rev;float weight;int diag()const{return r-q;}};
struct LongChain {vector<LongAnchor> anchors;double score=0;int coverage=0;int start=0,end=0,cid=-1;bool rev=false;};
static LongChain chain_anchors(vector<LongAnchor> anchors,int k) {
    LongChain out;if(anchors.empty())return out;
    sort(anchors.begin(),anchors.end(),[](const LongAnchor&a,const LongAnchor&b){return a.q!=b.q?a.q<b.q:a.r<b.r;});
    anchors.erase(unique(anchors.begin(),anchors.end(),[](const LongAnchor&a,const LongAnchor&b){return a.q==b.q&&a.r==b.r;}),anchors.end());
    int count=anchors.size();vector<float> dp(count);vector<int> prev(count,-1);float best=0;int besti=-1;
    for(int i=0;i<count;++i){auto& a=anchors[i];dp[i]=k*a.weight;
        int examined=0;
        for(int j=i-1;j>=0&&examined<256;--j){int dq=a.q-anchors[j].q;if(dq>12000)break;++examined;
            int dr=a.r-anchors[j].r;if(dq<=0||dr<=0)continue;int dd=abs(dr-dq);if(dd>max(400,dq/3))continue;
            int match=min(k,min(dq,dr));float penalty=.40f*dd+.012f*min(dq,dr)+(dd?0.35f*log2f(dd+1.f):0.f);
            float score=dp[j]+match*a.weight-penalty;
            if(score>dp[i]){dp[i]=score;prev[i]=j;}}
        if(dp[i]>best){best=dp[i];besti=i;}}
    if(besti<0)return out;
    for(int i=besti;i>=0;i=prev[i])out.anchors.push_back(anchors[i]);
    reverse(out.anchors.begin(),out.anchors.end());
    out.score=best;out.cid=out.anchors[0].cid;out.rev=out.anchors[0].rev;out.start=out.anchors[0].r-out.anchors[0].q;
    out.end=out.anchors.back().r+k;out.coverage=k;for(size_t i=1;i<out.anchors.size();++i)out.coverage+=min(k,out.anchors[i].q-out.anchors[i-1].q);
    return out;
}
static Candidate extend_chain(const Reference& ref,const string& q,const LongChain& chain,int k) {
    Candidate result;if(chain.anchors.empty())return result;
    struct Block{int q,r,len;};vector<Block> blocks;
    for(auto& a:chain.anchors){if(blocks.empty()){blocks.push_back({a.q,a.r,k});continue;}auto& b=blocks.back();
        if(a.q-a.r==b.q-b.r&&a.q<=b.q+b.len){b.len=max(b.len,a.q+k-b.q);continue;}
        if(a.q>=b.q+b.len&&a.r>=b.r+b.len)blocks.push_back({a.q,a.r,k});}
    int cid=chain.cid,cl=ref.ctg[cid].start,cr=cl+ref.ctg[cid].len,n=q.size();CigarBuilder cigar;
    int prefix=blocks[0].q,look=min(prefix,6000),rlook=min(blocks[0].r-cl,look+160);
    string leftq=q.substr(prefix-look,look),leftr=ref.seq.substr(blocks[0].r-rlook,rlook);reverse(leftq.begin(),leftq.end());reverse(leftr.begin(),leftr.end());
    GapAlignment left=align_gap(leftq,leftr,true);reverse(left.ops.begin(),left.ops.end());
    result.cid=cid;result.rev=chain.rev;result.pos=blocks[0].r-left.r;result.score=left.score;result.nm=left.nm;
    cigar.add(prefix-left.q,'S');cigar.add(left.ops);
    for(size_t i=0;i<blocks.size();++i){auto& b=blocks[i];if(i){auto& prev=blocks[i-1];int qe=prev.q+prev.len,re=prev.r+prev.len;
            auto gap=align_gap(q.substr(qe,b.q-qe),ref.seq.substr(re,b.r-re));cigar.add(gap.ops);result.score+=gap.score;result.nm+=gap.nm;}
        cigar.add(b.len,'M');int mismatches=0;for(int j=0;j<b.len;++j)mismatches+=(q[b.q+j]!=ref.seq[b.r+j]||q[b.q+j]=='N');result.score+=2*b.len-6*mismatches;result.nm+=mismatches;}
    auto last=blocks.back();int qe=last.q+last.len,re=last.r+last.len;look=min(6000,n-qe);rlook=min(cr-re,look+160);
    auto right=align_gap(q.substr(qe,look),ref.seq.substr(re,rlook),true);cigar.add(right.ops);cigar.add(n-qe-right.q,'S');
    result.end=re+right.r;result.score+=right.score;result.nm+=right.nm;result.cigar=cigar.str();result.seeds=chain.anchors.size();result.span=qe-prefix+left.q+right.q;return result;
}
string Mapper::map_long(const Read& read)const {
    string rc=revcomp(read.seq);int n=read.seq.size(),k=tech=="hifi"?19:17;vector<Hit> hits;hits.reserve(n*3);
    seed_hits(read.seq,false,k,tech=="hifi"?13:10,8192,200,hits);seed_hits(rc,true,k,tech=="hifi"?13:10,8192,200,hits);
    if(hits.size()<5){k=15;seed_hits(read.seq,false,k,7,8192,200,hits);seed_hits(rc,true,k,7,8192,200,hits);}
    vector<LongAnchor> anchors;anchors.reserve(hits.size());
    for(size_t i=0;i<hits.size();){size_t j=i+1;while(j<hits.size()&&hits[j].rev==hits[i].rev&&hits[j].q==hits[i].q)++j;
        float w=1.f/(1.f+.07f*log2f((float)(j-i)));
        for(size_t z=i;z<j;++z){auto h=hits[z];int r=h.d+h.q,cid=ref.locate(r);if(cid>=0)anchors.push_back({h.q,r,cid,h.rev,w});}i=j;}
    if(anchors.empty())return sam(read,nullptr,nullptr,0,false,0);
    sort(anchors.begin(),anchors.end(),[](const LongAnchor&a,const LongAnchor&b){if(a.cid!=b.cid)return a.cid<b.cid;if(a.rev!=b.rev)return a.rev<b.rev;return a.diag()<b.diag();});
    int width=max(256,n/25);
    struct Bin {size_t i,j;int key,cid;bool rev;};vector<Bin> bins;
    for(size_t i=0;i<anchors.size();){size_t j=i+1;auto a=anchors[i];int key=a.diag()/width;while(j<anchors.size()&&anchors[j].cid==a.cid&&anchors[j].rev==a.rev&&anchors[j].diag()/width==key)++j;bins.push_back({i,j,key,a.cid,a.rev});i=j;}
    struct Window {size_t i,j;float score;int cid,lo,hi;bool rev;};vector<Window>windows;vector<float> covered(n/64+1,0);vector<int> touched;
    for(size_t b=0;b<bins.size();++b){auto bin=bins[b];size_t end=bin.j;
        if(b+1<bins.size()&&bins[b+1].cid==bin.cid&&bins[b+1].rev==bin.rev&&bins[b+1].key==bin.key+1)end=bins[b+1].j;
        int mn=n,mx=0;for(size_t z=bin.i;z<end;++z){auto&a=anchors[z];int qb=a.q/64;if(covered[qb]==0)touched.push_back(qb);covered[qb]=max(covered[qb],a.weight);mn=min(mn,a.q);mx=max(mx,a.q);}
        float score=0;for(int qb:touched){score+=covered[qb]*64;covered[qb]=0;}touched.clear();score+=(mx-mn)*.035f;
        windows.push_back({bin.i,end,score,bin.cid,bin.key*width,(bin.key+2)*width,bin.rev});}
    sort(windows.begin(),windows.end(),[](auto&a,auto&b){return a.score>b.score;});vector<LongChain> chains;vector<Window> done;
    for(auto& w:windows){if(done.size()>=12||w.score<max(50.f,windows[0].score*.16f))break;bool duplicate=false;
        for(auto& d:done)if(w.cid==d.cid&&w.rev==d.rev&&abs(w.lo-d.lo)<width)duplicate=true;
        if(duplicate)continue;
        done.push_back(w);vector<LongAnchor> part(anchors.begin()+w.i,anchors.begin()+w.j);auto c=chain_anchors(move(part),k);
        if(c.anchors.size()<2||c.score<20)continue;
        bool near=false;for(auto& a:chains)if(a.cid==c.cid&&a.rev==c.rev&&abs(a.start-c.start)<max(100,n/5)){near=true;if(c.score>a.score)a=move(c);break;}
        if(!near)chains.push_back(move(c));}
    if(chains.empty())return sam(read,nullptr,nullptr,0,false,0);
    sort(chains.begin(),chains.end(),[](auto&a,auto&b){return a.score>b.score;});
    vector<pair<Candidate,int>> aligned;
    for(int i=0;i<(int)chains.size()&&i<12;++i){if(i&&chains[i].score<chains[0].score*.65)break;auto a=extend_chain(ref,chains[i].rev?rc:read.seq,chains[i],k);if(a.end>a.pos&&a.score>30)aligned.push_back({move(a),i});}
    if(aligned.empty())return sam(read,nullptr,nullptr,0,false,0);
    sort(aligned.begin(),aligned.end(),[](auto&a,auto&b){return a.first.score>b.first.score;});auto& best=aligned[0];double second=0;
    for(int i=0;i<(int)chains.size();++i)if(i!=best.second)second=max(second,chains[i].score);
    double margin=max(0.,1.-second/max(1.,chains[best.second].score));int mq=min(60,(int)(margin*180));
    if(aligned.size()>1){int ds=best.first.score-aligned[1].first.score;int aq=min(60,ds*2);mq=aq;}
    if(best.first.span<n*.5)mq=min(mq,5);
    if(best.first.score<n*.8)mq=min(mq,10);
    if(chains[best.second].coverage<max(50,n/12))mq=min(mq,10);
    return sam(read,&best.first,nullptr,0,false,mq);
}
