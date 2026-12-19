#pragma once
#include "weave.h"
#include <array>

namespace rw {

// Only used for reducing broad families. Compare multisets of exact
// triples and chemically reduced four-letter words.
struct Sketch {
    vector<int> words;
    explicit Sketch(const Protein& p) {
        const int cl[K]={0,1,2,2,3,2,2,4,5,6,6,1,6,7,8,0,0,7,7,6,9};
        int exact=0,coarse=0;
        for(int i=0;i<p.size();i++){
            int a=p.aa[i];
            exact=(exact*21+a)%9261;
            coarse=(coarse*10+cl[a])%10000;
            if(i>=2) words.push_back(exact);
            if(i>=3) words.push_back(coarse+9261);
        }
        std::sort(words.begin(),words.end());
    }
    float similarity(const Sketch& b) const {
        size_t i=0,j=0;
        int overlap=0;
        while(i<words.size() && j<b.words.size()) {
            if(words[i]<b.words[j]) ++i;
            else if(words[i]>b.words[j]) ++j;
            else {++i;++j;++overlap;}
        }
        return 2.f*(overlap+1)/(words.size()+b.words.size()+2);
    }
};

vector<vector<int>> groupByWords(const vector<Protein>& input,const vector<int>& ids,int k) {
    int n=ids.size();
    vector<Sketch> sig;
    for(int i:ids)sig.emplace_back(input[i]);
    vector<int> order(n);
    std::iota(order.begin(),order.end(),0);
    std::stable_sort(order.begin(),order.end(),[&](int i,int j){
        return input[ids[i]].size()<input[ids[j]].size();
    });
    int center=order[n/2];
    vector<vector<int>> groups(k);
    Grid affinity(k,vector<float>(n));
    vector<float> nearest(n);
    vector<bool> selected(n);
    for(int t=0;t<k;t++){
        groups[t].push_back(ids[center]);
        selected[center]=true;
        #pragma omp parallel for schedule(dynamic,8) if(n>=128)
        for(int i=0;i<n;i++) if(!selected[i])
            affinity[t][i]=sig[center].similarity(sig[i]);
        float low=2;
        for(int i=0;i<n;i++) if(!selected[i]){
            nearest[i]=std::max(nearest[i],affinity[t][i]);
            if(nearest[i]<low){low=nearest[i];center=i;}
        }
    }
    std::stable_sort(order.begin(),order.end(),[&](int i,int j){return nearest[i]>nearest[j];});
    int cap=std::max(12,3*(n+k-1)/k);
    for(int i:order) if(!selected[i]){
        float top=-1;
        int best=0;
        for(int t=0;t<k;t++) if(int(groups[t].size())<cap){
            float value=affinity[t][i]/(1.f+.005f*groups[t].size());
            if(value>top){top=value;best=t;}
        }
        groups[best].push_back(ids[i]);
    }
    return groups;
}

// Make a proxy for a completed group. Minority insertions remain in
// its coordinate map as -2 so no columns are lost during expansion.
Protein summarize(const Alignment& group,const vector<Protein>& input,vector<int>& map){
    Protein p;
    map.assign(group.width(),-2);
    for(int j=0;j<group.width();j++){
        std::array<int,K> counts{};
        int occupancy=0;
        for(int i=0;i<group.size();i++){
            int u=group.pos[i][j];
            if(u>=0) {
                ++occupancy;
                ++counts[input[group.ids[i]].aa[u]];
            }
        }
        if(2*occupancy<group.size()) continue;
        int letter=0;
        float best=-1e20f;
        for(int a=0;a<K;a++) if(counts[a]){
            float z=counts[a];
            for(int b=0;b<K;b++)z+=counts[b]*scores.regular[a][b];
            if(z>best) {best=z;letter=a;}
        }
        map[j]=p.size();
        p.aa.push_back(letter);
    }
    if(!p.size()){
        p.aa=input[group.ids[0]].aa;
        for(int j=0;j<group.width();j++) if(group.pos[0][j]>=0)map[j]=group.pos[0][j];
    }
    p.prepare();
    return p;
}

Alignment alignGroups(const vector<Protein>& input,const vector<int>& ids){
    int n=ids.size();
    if(n==1)return Alignment(ids[0],input[ids[0]].size());
    int64_t length=0;
    for(int id:ids)length+=input[id].size();
    int capacity=std::clamp(int(31000LL*n/length),4,96);
    vector<Alignment> leaves;
    vector<Protein> seq;
    if(n<=capacity){
        for(int i=0;i<n;i++){
            seq.push_back(input[ids[i]]);
            leaves.emplace_back(i,seq.back().size());
        }
        Alignment a=alignFamily(seq,std::move(leaves));
        for(int& i:a.ids)i=ids[i];
        return a;
    }

    auto sets=groupByWords(input,ids,capacity);
    vector<Alignment> groups;
    for(int i=0;i<capacity;i++){
        groups.push_back(alignGroups(input,sets[i]));
        leaves.emplace_back(i,0);
        seq.push_back(summarize(groups.back(),input,leaves.back().pos[0]));
    }
    Alignment master=alignFamily(seq,std::move(leaves));
    Alignment result;
    for(int i=0;i<master.size();i++){
        auto& group=groups[master.ids[i]];
        for(int r=0;r<group.size();r++){
            result.ids.push_back(group.ids[r]);
            result.pos.emplace_back(master.width(),-1);
            int k=0;
            for(int j=0;j<master.width();j++) if(master.pos[i][j]!=-1)
                result.pos.back()[j]=group.pos[r][k++];
        }
    }
    return result;
}
} // namespace rw
