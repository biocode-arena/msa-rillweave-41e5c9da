#pragma once
#include "posterior.h"
#include <omp.h>

namespace rw {
using std::vector;
using std::pair;

struct Alignment {
    vector<int> ids;
    // Each nonnegative index points to an ungapped residue. -1 is
    // an inserted gap, -2 a column retained from a subordinate profile.
    vector<vector<int>> pos;
    int width() const { return pos.empty()?0:int(pos[0].size()); }
    int size() const { return int(ids.size()); }
    Alignment()=default;
    Alignment(int i,int n):ids{i},pos(1,vector<int>(n)) {
        std::iota(pos[0].begin(),pos[0].end(),0);
    }
};

using Path=vector<unsigned char>; // bit 0 consumes left, bit 1 consumes right
Alignment merge(const Alignment& a,const Alignment& b,const Path& path) {
    Alignment c;
    auto add=[&](const Alignment& x,int bit){
        for(int r=0;r<x.size();r++){
            c.ids.push_back(x.ids[r]);
            c.pos.emplace_back(path.size());
            auto& row=c.pos.back();
            int i=0;
            for(size_t j=0;j<path.size();j++)
                row[j]=path[j]&bit ? x.pos[r][i++] : -1;
        }
    };
    add(a,1); add(b,2); return c;
}

Alignment project(const Alignment& in,const vector<int>& side,int selected) {
    Alignment p;
    vector<int> keep(in.width());
    for(int r=0;r<in.size();r++) if(side[in.ids[r]]==selected)
        for(int j=0;j<in.width();j++) if(in.pos[r][j]!=-1) keep[j]=1;
    for(int r=0;r<in.size();r++) if(side[in.ids[r]]==selected){
        p.ids.push_back(in.ids[r]);
        p.pos.emplace_back();
        auto& row=p.pos.back();
        row.reserve(in.width());
        for(int j=0;j<in.width();j++) if(keep[j]) row.push_back(in.pos[r][j]);
    }
    return p;
}

vector<vector<int>> inverse(const Alignment& a) {
    vector<vector<int>> result(a.size());
    for(int r=0;r<a.size();r++){
        result[r].reserve(a.width());
        for(int i=0;i<a.width();i++) if(a.pos[r][i]>=0) result[r].push_back(i);
    }
    return result;
}

// The reward for a column is the expected number of aligned pairs.
// Between two rewarded matches one gap run suffices to account for
// the change of diagonal. At zero extension cost this gives an exact
// sparse DP, with a prefix maximum for changing diagonals.
struct Chain {
    struct Node { int x,y,previous; float value; };
    vector<Node> nodes;
    int n,m;
    vector<int> prefix, diagonal;
    vector<float> row;
    vector<int> occupied;
    float penalty,tip;
    int tail=0;
    float best;
    Chain(int n,int m,float g,float t):n(n),m(m),prefix(m+1),diagonal(n+m+1),
        row(m),penalty(g),tip(t*g),best(n==m?0:-tip){
        nodes.reserve(4*(n+m));
        nodes.push_back({-1,-1,-1,-1.e30f});
    }
    void add(int j, float w) {
        if(row[j]==0)occupied.push_back(j);
        row[j]+=w;
    }
    void advance(int i) {
        int begin=nodes.size();
        for(int j:occupied) {
            int diag=i-j+m;
            float top=i==j?0:-tip;
            int prev=0;
            int same=diagonal[diag];
            if(nodes[same].value>top) {top=nodes[same].value;prev=same;}
            for(int k=j;k>0;k-=k&-k){
                int p=prefix[k];
                if(nodes[p].value-penalty>top){
                    top=nodes[p].value-penalty; prev=p;
                }
            }
            float score=top+row[j];
            row[j]=0;
            int index=nodes.size();
            nodes.push_back({i,j,prev,score});
            diagonal[diag]=index;
            float total=score-(n-i==m-j?0:tip);
            if(total>best) { best=total; tail=index; }
        }
        for(int p=begin;p<(int)nodes.size();p++){
            for(int k=nodes[p].y+1;k<=m;k+=k&-k)
                if(nodes[prefix[k]].value<nodes[p].value)prefix[k]=p;
        }
        occupied.clear();
    }
    Path result() const {
        Path path;
        int i=n,j=m;
        for(int p=tail;;p=nodes[p].previous){
            int left=i-1-nodes[p].x,right=j-1-nodes[p].y;
            int steps=std::min(left,right);
            int after=i==n?0:p==0?steps:steps/2;
            path.insert(path.end(),after,3);
            path.insert(path.end(),std::abs(left-right),left>right?1:2);
            path.insert(path.end(),steps-after,3);
            if(!p) break;
            path.push_back(3);
            i=nodes[p].x;j=nodes[p].y;
        }
        std::reverse(path.begin(),path.end());
        return path;
    }
};

Alignment posteriorMerge(const Alignment& a,const Alignment& b,const Library& lib,const vector<float>& wt) {
    auto r=inverse(b);
    float unit=0;
    for(int x:a.ids)for(int y:b.ids)unit+=wt[x]*wt[y];
    Chain dp(a.width(),b.width(),.030f*unit,.17f);
    for(int u=0;u<a.width();u++){
        for(int i=0;i<a.size();i++){
            int pos=a.pos[i][u],x=a.ids[i];
            if(pos<0)continue;
            for(int j=0;j<b.size();j++){
                int y=b.ids[j];
                float w=wt[x]*wt[y];
                for(auto e:lib[x][y][pos])dp.add(r[j][e.col],w*e.val);
            }
        }
        dp.advance(u);
    }
    return merge(a,b,dp.result());
}

struct Guide{
    vector<pair<int,int>> joins;
    vector<vector<int>> leaves;
    explicit Guide(Grid sim){
        int n=sim.size();
        vector<int> label(n);
        leaves.resize(2*n-1);
        for(int i=0;i<n;i++){label[i]=i;leaves[i]={i};}
        for(int t=n;t<2*n-1;t++){
            int x=-1,y=-1;
            float best=-1;
            for(int i=0;i<n;i++) if(label[i]>=0)
                for(int j=i+1;j<n;j++) if(label[j]>=0 && sim[i][j]>best){
                    x=i;y=j;best=sim[i][j];
                }
            int l=label[x],r=label[y];
            joins.emplace_back(l,r);
            leaves[t]=leaves[l];
            leaves[t].insert(leaves[t].end(),leaves[r].begin(),leaves[r].end());
            for(int i=0;i<n;i++)if(label[i]>=0 && i!=x && i!=y) {
                float a=sim[i][x],b=sim[i][y];
                sim[i][x]=sim[x][i]=0.35f*std::max(a,b)+0.325f*(a+b);
            }
            label[x]=t;label[y]=-1;
        }
    }
};

// Update all tables from the same snapshot. For many rows retain the
// intermediates that align reliably to both endpoints.
using Pairs=vector<pair<int,int>>;
Library consistent(const Library& lib,const Pairs& pairs,const vector<Protein>& seq,
                   const vector<float>& weight,const Grid& sim,int cap) {
    int n=lib.size();
    Library next(n,vector<Sparse>(n));
    #pragma omp parallel for schedule(dynamic)
    for(size_t q=0;q<pairs.size();q++){
        auto [x,y]=pairs[q];
        int l=seq[x].size(),m=seq[y].size();
        vector<float> row(m);
        auto& dst=next[x][y];
        vector<float> effect(n);
        vector<int> bridge;
        for(int k=0;k<n;k++) if(k!=x && k!=y){
            effect[k]=weight[k]*powf(.05f+std::min(sim[x][k],sim[y][k]),.8f);
            bridge.push_back(k);
        }
        if(bridge.size()>20) {
            std::stable_sort(bridge.begin(),bridge.end(),
                [&](int a,int b){return effect[a]>effect[b];});
            bridge.resize(20);
        }
        float total=0;
        for(int k:bridge) total+=effect[k];
        // In a small family there may be just one intermediate. Keep
        // at least the uniform per-member share for direct evidence.
        float own=std::max({.21f,1.f/n,.75f*sim[x][y]*sim[x][y]});
        for(int k:bridge) effect[k]*=(1-own)/total;
        dst.index.reserve(l+1);
        bool sparse=m>1600;
        vector<int> touched;
        for(int i=0;i<l;i++){
            if(!sparse) std::fill(row.begin(),row.end(),0);
            for(auto e:lib[x][y][i]){
                if(sparse)touched.push_back(e.col);
                row[e.col]=e.val*own;
            }
            for(int k:bridge) {
                for(auto e:lib[x][k][i]){
                    float s=e.val*effect[k];
                    for(auto f:lib[k][y][e.col]){
                        if(sparse && !row[f.col])touched.push_back(f.col);
                        row[f.col]+=s*f.val;
                    }
                }
            }
            if(sparse) {
                // Preserve the strip's memory access advantage on long inputs.
                int first=dst.entries.size();
                for(int j:touched){
                    if(row[j]>=.012f)dst.entries.push_back({j,row[j]});
                    row[j]=0;
                }
                touched.clear();
                dst.finishRow(first,cap,true);
            }else dst.addRow(row.data(),0,m,.012f,cap);
        }
        next[y][x]=dst.transpose(m);
    }
    return next;
}

Alignment alignFamily(const vector<Protein>& seq,vector<Alignment> leaves) {
    const int n=seq.size();
    if(n==1) return std::move(leaves[0]);
    Grid sim(n,vector<float>(n));
    Pairs pairs;
    for(int i=0;i<n;i++)for(int j=i+1;j<n;j++) pairs.emplace_back(i,j);
    // Launch the longest jobs first. Each owns both orientations of
    // its table and writes to disjoint entries in the similarity grid.
    auto work=[&](const auto& p){return int64_t(seq[p.first].size())*seq[p.second].size();};
    std::stable_sort(pairs.begin(),pairs.end(),[&](auto a,auto b){return work(a)>work(b);});
    Library lib(n,vector<Sparse>(n));
    const int cap=n<=20?24:n<=55?13:8;
    #pragma omp parallel for schedule(dynamic) if(pairs.size()>1)
    for(size_t q=0;q<pairs.size();q++){
        auto [x,y]=pairs[q];
        lib[x][y]=pairwise(seq[x],seq[y],sim[x][y],cap);
        sim[y][x]=sim[x][y];
        lib[y][x]=lib[x][y].transpose(seq[y].size());
    }
    vector<float> wt(n);
    for(int i=0;i<n;i++){
        float redundancy=1;
        for(float s:sim[i]) redundancy+=s*s*s;
        wt[i]=1/redundancy;
    }
    Guide guide(sim);
    if(n>2) for(int r=0;r<2;r++)lib=consistent(lib,pairs,seq,wt,sim,cap);
    leaves.reserve(2*n-1);
    for(auto [x,y]:guide.joins) {
        leaves.push_back(posteriorMerge(leaves[x],leaves[y],lib,wt));
        leaves[x]={}; leaves[y]={};
    }
    Alignment a=std::move(leaves.back());
    if(n==2) return a;
    // Each tree edge determines a two-profile realignment. One of the
    // two edges incident to the root is redundant. Cap refinement work
    // on highly unbalanced trees in terms of cross-profile pairs.
    int remaining=6*n*n;
    for(int g=0;g<int(guide.leaves.size())-2;g++){
        int k=guide.leaves[g].size();
        if(k*(n-k)>remaining) continue;
        remaining-=k*(n-k);
        vector<int> side(n);
        for(int id:guide.leaves[g])side[id]=1;
        a=posteriorMerge(project(a,side,0),project(a,side,1),lib,wt);
    }
    return a;
}
} // namespace rw
