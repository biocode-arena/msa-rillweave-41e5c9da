#include <cstdint>
#include <iostream>
#include <fstream>
#include <cctype>
#include <map>
#include <stdexcept>
#include "groups.h"

namespace rw {
using std::string;

struct Record {
    string header, sequence;
    int id=-1;
};

vector<Record> readInput(const char* file){
    std::ifstream in(file);
    vector<Record> records;
    string line;
    const string gaps="-~.+#";
    while(std::getline(in,line)){
        if(!line.empty() && line.back()=='\r')line.pop_back();
        size_t start=line.find_first_not_of(" \t");
        if(start==string::npos) continue;
        if(line[start]=='>'){
            records.push_back({line.substr(start),""});
        }else{
            if(records.empty())throw std::runtime_error("missing FASTA header");
            for(unsigned char c:line) {
                if(!std::isspace(c) && gaps.find(c)==string::npos)
                    records.back().sequence.push_back(std::toupper(c));
            }
        }
    }
    if(records.empty())throw std::runtime_error("no sequences");
    return records;
}

void run(const char* input,const char* output){
    auto records=readInput(input);
    std::map<string,int> unique;
    vector<Protein> proteins;
    for(auto& row:records){
        if(row.sequence.empty())continue;
        auto [it,added]=unique.emplace(row.sequence,int(proteins.size()));
        row.id=it->second;
        if(added){
            auto& p=proteins.emplace_back();
            for(char c:row.sequence)p.aa.push_back(code(c));
            p.prepare();
        }
    }
    vector<int> ids(proteins.size()),lookup(proteins.size());
    std::iota(ids.begin(),ids.end(),0);
    Alignment a;
    if(!ids.empty())a=alignGroups(proteins,ids);
    for(int i=0;i<a.size();i++)lookup[a.ids[i]]=i;
    std::ofstream out(output);
    for(const auto& row:records){
        out<<row.header<<'\n';
        int used=0;
        for(int j=0;j<a.width();j++){
            int p=row.id<0?-1:a.pos[lookup[row.id]][j];
            if(p>=0){
                if(p!=used || size_t(p)>=row.sequence.size())
                    throw std::runtime_error("inconsistent residue order");
                ++used;
            }
            out<<(p<0?'-':row.sequence[p]);
            if(j%80==79)out<<'\n';
        }
        if(size_t(used)!=row.sequence.size())throw std::runtime_error("incomplete row");
        if(a.width()%80)out<<'\n';
    }
    out.close();
    if(!out)throw std::runtime_error("cannot write output");
}
} // namespace rw

int main(int argc,char** argv){
    if(argc!=4)return 2;
    try{
        omp_set_dynamic(0);
        omp_set_num_threads(std::clamp(std::stoi(argv[3]),1,32));
        rw::run(argv[1],argv[2]);
        return 0;
    }catch(const std::exception& e){
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}
