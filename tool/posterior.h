#pragma once
#include "scores.h"
#include <cstdint>
#include <numeric>
#include <memory>
#include <utility>

namespace rw {
using Grid=std::vector<std::vector<float>>;

struct Edge { int col; float val; };
struct Sparse {
    std::vector<int> index;
    std::vector<Edge> entries;
    int size() const { return index.empty()?0:int(index.size())-1; }
    struct Range {
        std::vector<Edge>::const_iterator b,e;
        auto begin() const { return b; }
        auto end() const { return e; }
    };
    Range operator[](int i) const {
        return {entries.begin()+index[i],entries.begin()+index[i+1]};
    }
    void addRow(const float* row, int start, int count, float cutoff, int cap) {
        int b=entries.size();
        for(int j=0;j<count;j++) if(row[j]>=cutoff) entries.push_back({start+j,row[j]});
        finishRow(b,cap,false);
    }
    void finishRow(int b,int cap,bool unsorted) {
        if(index.empty()) index.push_back(0);
        if(int(entries.size())>b+cap) {
            auto stronger=[](Edge a,Edge b){
                return a.val==b.val ? a.col<b.col : a.val>b.val;
            };
            std::nth_element(entries.begin()+b,entries.begin()+b+cap,entries.end(),stronger);
            entries.resize(b+cap);
            unsorted=true;
        }
        if(unsorted){
            std::sort(entries.begin()+b,entries.end(),[](Edge a,Edge b){return a.col<b.col;});
        }
        index.push_back(entries.size());
    }
    Sparse transpose(int m) const {
        Sparse r;
        r.index.resize(m+1,0);
        r.entries.resize(entries.size());
        for(auto e:entries) r.index[e.col+1]++;
        std::partial_sum(r.index.begin(),r.index.end(),r.index.begin());
        auto last=r.index;
        for(int i=0;i<size();i++) for(auto e:(*this)[i])
            r.entries[last[e.col]++]={i,e.val};
        return r;
    }
};

struct Model {
    double open,extend,second,decay,tip,tail;
    float odds[K][K];
    bool context;
    Model(bool remote):context(remote){
        if(remote) {
            open=4.73; extend=.66; second=7.31; decay=.115; tip=2.62; tail=.066;
        } else {
            open=4.4; extend=.58; second=6.8; decay=.075; tip=2.15; tail=.035;
        }
        for(int i=0;i<K;i++)for(int j=0;j<K;j++){
            float s=remote ? scores.distant[i][j]*1.03f-.015f :
                scores.regular[i][j]*.68f+.065f+(i==j && i<20?.34f:0.f);
            odds[i][j]=expf(s);
        }
    }
};
const Model ordinary(false), remote(true);
using Library=std::vector<std::vector<Sparse>>;

// The working strip covers every cell on ordinary inputs. Its left
// boundary is monotonic, so gap vectors need no copies between rows.
struct Strip {
    int width;
    std::vector<int> begin;
    Strip(int n,int m):width(m),begin(n) {
        if(int64_t(n)*m<=10000000) return;
        width=std::min(m,std::max(96,std::min(1600,10000000/n)));
        for(int i=0;i<n;i++){
            int mid=int((i+.5)*m/n);
            begin[i]=std::clamp(mid-width/2,0,m-width);
        }
    }
};

// Sum paths with one or more matches. The two ways to extend a gap
// implement separate length distributions for short and long insertions.
// The reverse pass supplies the suffix at each possible match.
inline void partition(const Protein& x,const Protein& y,const Model& p,
                      const Strip& strip, double* prefix, float* post) {
    int n=x.size(),m=y.size(),w=strip.width;
    double a=exp(-p.open),b=exp(-p.extend), c=exp(-p.second),d=exp(-p.decay);
    std::vector<double> end(std::max(n,m)+1,1.0);
    for(int i=1;i<int(end.size());i++)
        end[i]=exp(-p.tip-p.tail*(i-1))+.003*exp(-.003*std::min(i-1,50000));
    Grid subst(K,std::vector<float>(m));
    for(int k=0;k<K;k++)for(int j=0;j<m;j++)
        subst[k][j]=p.odds[k][y.aa[j]]*(p.context?y.bias[j]:1.f);

    std::vector<double> v(m),longv(m),sum(m),rescale(n,1);
    double z=0,unit=1;
    for(int i=0;i<n;i++){
        const int l=strip.begin[i],r=l+w;
        auto row=prefix+size_t(i)*w;
        double h=0,longh=0,peak=0;
        double diag=(l>0 && i>0 && l>strip.begin[i-1] && l<=strip.begin[i-1]+w)?sum[l-1]:0;
        double start=end[i]*unit,finish=end[n-i-1];
        double factor=p.context?x.bias[i]:1.;
        const auto *emit=subst[x.aa[i]].data();
        for(int j=l;j<r;j++){
            double before=diag+start*end[j];
            row[j-l]=before;
            double f=before*emit[j]*factor;
            diag=sum[j];
            sum[j]=f+h+longh+v[j]+longv[j];
            h=f*a+h*b; longh=f*c+longh*d;
            v[j]=f*a+v[j]*b; longv[j]=f*c+longv[j]*d;
            z+=f*finish*end[m-1-j];
            peak=std::max(peak,f);
        }
        if(peak>0x1p160){
            const double scale=0x1p-160;
            rescale[i]=scale;
            z*=scale; unit*=scale;
            for(int j=l;j<r;j++) { v[j]*=scale; longv[j]*=scale; sum[j]*=scale; }
        }
    }
    std::fill(v.begin(),v.end(),0.);
    std::fill(longv.begin(),longv.end(),0.);
    std::fill(sum.begin(),sum.end(),0.);
    // Keep reverse values in reciprocal units so prefix * suffix is
    // already a marginal probability, even for very long strong matches.
    unit=1/z;
    for(int i=n-1;i>=0;i--){
        int l=strip.begin[i],r=l+w;
        auto row=prefix+size_t(i)*w;
        auto out=post+size_t(i)*w;
        double h=0,longh=0;
        double diag=(r<m && i+1<n && r<strip.begin[i+1]+w && r>=strip.begin[i+1])?sum[r]:0;
        if(rescale[i]!=1){
            double scale=rescale[i];
            unit*=scale; diag*=scale;
            for(int j=l;j<r;j++) {v[j]*=scale;longv[j]*=scale;sum[j]*=scale;}
        }
        double start=end[n-i-1]*unit;
        double factor=p.context?x.bias[i]:1.;
        const auto *emit=subst[x.aa[i]].data();
        for(int j=r-1;j>=l;j--){
            double f=(diag+start*end[m-j-1])*emit[j]*factor;
            out[j-l]=float(row[j-l]*f);
            diag=sum[j];
            sum[j]=f+h+longh+v[j]+longv[j];
            h=f*a+h*b; longh=f*c+longh*d;
            v[j]=f*a+v[j]*b;longv[j]=f*c+longv[j]*d;
        }
    }
}

inline Sparse pairwise(const Protein& x,const Protein& y,float& sim,int cap) {
    int n=x.size(),m=y.size();
    Strip strip(n,m);
    int w=strip.width;
    size_t cells=size_t(n)*w;
    std::unique_ptr<double[]> prefix(new double[cells]);
    std::unique_ptr<float[]> post(new float[cells]);
    partition(x,y,ordinary,strip,prefix.get(),post.get());
    double ident=0,mass=0;
    for(int i=0;i<n;i++){
        auto row=post.get()+size_t(i)*w;
        for(int j=0;j<w;j++) {
            float p=row[j];
            mass+=p;
            if(x.aa[i]==y.aa[j+strip.begin[i]] && x.aa[i]!=20)ident+=p;
        }
    }
    float weight=std::clamp((.48-ident/(mass+.01))*4.4,0.,.72);
    if(weight>.001f) {
        std::unique_ptr<float[]> alt(new float[cells]);
        partition(x,y,remote,strip,prefix.get(),alt.get());
        for(size_t i=0;i<cells;i++) post[i]+=weight*(alt[i]-post[i]);
    }
    Sparse result;
    result.index.reserve(n+1);
    float value=0;
    for(int i=0;i<n;i++){
        auto row=post.get()+size_t(i)*w;
        result.addRow(row,strip.begin[i],w,.023f,cap);
        value+=*std::max_element(row,row+w);
    }
    sim=value/sqrt(double(n)*m);
    return result;
}
} // namespace rw
