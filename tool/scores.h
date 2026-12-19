#pragma once
#include <cmath>
#include <string>
#include <vector>
#include <algorithm>

namespace rw {
constexpr int K = 21;
const std::string alphabet="ARNDCQEGHILKMFPSTWYV";
int code(char c) {
    auto p=alphabet.find(c);
    return p==std::string::npos ? 20 : (int)p;
}

struct Scores {
    float regular[K][K]{}, distant[K][K]{};
    float traits[K][2]{};
    Scores() {
        double bg[K]{};
        // Supplied mini set, aggregated over *all* eight families.
        // Unaligned marginal counts and symmetric (double-count diagonal)
        // uppercase aligned pair counts. Lower triangle, alphabet order.
        const int total[] = {
            1425,1048,662,938,227,602,1261,1165,402,934,
            1659,902,402,787,962,922,945,234,564,1159
        };
        const int obs[] = {
            762,
            225, 462,
            101,  76,  70,
             97,  86,  41, 332,
             44,  16,  10,   4,  92,
            103,  98,  42,  78,   3,  76,
            248, 262,  98, 244,  12, 192, 748,
            147,  67,  37,  36,  19,  28,  67, 640,
             62,  72,  29,  36,   8,  31,  78,  37,  72,
            292,  90,  44,  18,  30,  33, 101,  52,  30, 492,
            416, 174,  65,  43,  39,  63, 124,  81,  42, 635, 1458,
            160, 218,  49,  80,   7,  73, 202,  53,  37,  58,  74, 246,
            111,  45,  26,  14,  11,  16,  44,  25,   9, 120, 242,  31,  44,
            142,  58,  14,  15,  12,  29,  51,  36,  36, 171, 362,  27,  69, 258,
             54,  30,  20,  44,   3,  21,  51,  27,  13,  19,  34,  29,   8,  26, 328,
            202,  95,  62,  60,  16,  48, 134, 108,  31,  69, 116,  63,  34,  46,  40, 176,
            185,  91,  50,  79,  24,  49, 126,  56,  38,  86, 142,  55,  47,  49,  22, 131, 174,
             41,  24,  10,   5,   2,  10,  12,  12,  12,  31,  63,  15,  19,  32,   1,   4,  21,  28,
             79,  59,  29,  12,   8,  31,  73,  28,  17,  76, 135,  38,  31,  77,  13,  25,  30,  45, 110,
            353,  77,  42,  32,  50,  50,  98,  72,  44, 529, 634,  60,  83, 215,  29, 103, 135,  37,  69, 638,
        };
        double marg[20]={}, n=0;
        double count[20][20], t[20][20];
        int p=0;
        for(int i=0;i<20;i++){
            bg[i]=total[i]/17200.0;
            for(int j=0;j<=i;j++) count[i][j]=count[j][i]=obs[p++];
        }
        for(int i=0;i<20;i++) for(int j=0;j<20;j++) {
            n+=count[i][j]; marg[i]+=count[i][j];
        }
        for(int i=0;i<20;i++) for(int j=0;j<20;j++){
            auto both=[&](std::string g){
                return g.find(alphabet[i])!=g.npos && g.find(alphabet[j])!=g.npos;
            };
            // Prior is a set of overlapping groups, with separate terms
            // for strong similarities and for residue conservation.
            double s = -1.15 + 0.91*both("ACVILMFWY") + 0.88*both("RKDEQNHS")
                + 0.55*both("VILM") + 0.34*both("VILMF") + 0.64*both("FYWH")
                + 0.60*both("AGST") + 0.35*both("STNQD") + 0.35*both("ASTV")
                + 0.38*both("NDEQ") + 0.34*both("RKHQ") + 0.56*both("RK")
                + 0.48*both("DE") + 0.39*both("ST") + 0.39*both("FY");
            if (i==j) s=1.30-0.53*log(bg[i]/0.08)+0.78*both("GPWC");
            const double e=marg[i]*marg[j]/n;
            double data=log((count[i][j]+0.5)/(e+0.5));
            t[i][j]=exp(0.49*s+0.78*data);
        }
        // Balance to preserve the background distribution.
        for(int it=0;it<15;it++){
            double scale[20];
            for(int i=0;i<20;i++){
                double sum=0;
                for(int j=0;j<20;j++) sum+=t[i][j]*bg[j];
                scale[i]=1/sqrt(sum);
            }
            for(int i=0;i<20;i++) for(int j=0;j<20;j++) t[i][j]*=scale[i]*scale[j];
        }
        for(int i=0;i<K;i++) for(int j=0;j<K;j++){
            regular[i][j]=(i<20 && j<20) ? 1.30*log(t[i][j]) : -0.15;
        }
        // Regularized fit on the same development set, in natural log units.
        // Symmetric substitution terms (lower triangle), scaled by 10000.
        const int fitted[] = {
             4486,
             -833,  9510,
             -179,  1523,  7798,
            -3835, -2205,  1725,  8514,
             1148, -4496, -1983, -10790, 25710,
            -1101,  2520,  3266,  4114, -9975,  5942,
            -2101,   908,  2052,  3933, -8231,  4578,  5798,
            -1918, -4330, -2369, -5542, -2277, -4796, -6338, 16887,
            -1077,  3812,  2444,   617, -1831,  3466,  2204,    69, 12425,
             2254, -4195, -3250, -12342,   786, -5942, -5720, -6819, -3725,  9727,
              170, -4122, -4864, -10584, -1610, -6042, -8450, -7635, -5201,  8276,  7412,
             -570,  6222,   900,  -243, -7582,  2859,  1549, -3361,  1767, -4759, -7445,  7929,
             2749, -2201,    41, -7310,   926, -3954, -4323, -4736, -4506,  7992,  8497, -2202,  9033,
              325, -4753, -8162, -11053, -2688, -4508, -7781, -6536,  2085,  4883,  5785, -7519,  5586, 11700,
            -6197, -6870, -3713, -2387, -11161, -4284, -5765, -6337, -4605, -10420, -10871, -4854, -9546, -6553, 16275,
             1333,  -537,  2678,   537, -2387,    13,  -274,  1425,   164, -3498, -4697,  -342, -1723, -4160, -2572,  3386,
             1485, -2901, -1488,  -528,  1291, -2595, -2955, -1768,  -849,  -481, -2055, -4011,  1540, -2576, -5516,  2600,  5533,
             1489, -1067, -1122, -8563, -3836, -1998, -7596, -4418,  4369,  2351,  2782, -1877,  5704,  6706, -15919, -9950,  1487, 21155,
              224,  -874,   144, -8661, -1551,  -213, -1467, -4574,  1059,  1946,  1871, -1616,  3016,  8112, -6784, -4255, -1729, 12696, 14799,
             2485, -6629, -5012, -9808,  2869, -4450, -7041, -5901, -2187, 11281,  6931, -6112,  4973,  4797, -9372, -2214,  1190,  2099,   147,  8892,
        };
        p=0;
        for(int i=0;i<K;i++){
            for(int j=0;j<=i;j++)
                distant[i][j]=distant[j][i]=(i==20 ? -.08f : fitted[p++]*.0001f);
            if(i==20) continue;
            auto group=[&](const std::string& set,float mean){
                return float(set.find(alphabet[i])!=set.npos)-mean;
            };
            float core=group("ILVFWYMAC",.4f);
            float bend=group("GPSDN",.28f);
            float charge=group("EDRK",.24f);
            traits[i][0]=.22405f*core-.08827f*bend-.02947f*charge;
            traits[i][1]=-.07385f*core+.07736f*bend+.05031f*charge;
        }
    }
};

const Scores scores;
struct Protein {
    std::vector<int> aa;
    std::vector<float> bias;
    int size() const { return int(aa.size()); }
    void prepare(){
        bias.resize(size());
        for(int i=0;i<size();i++){
            float z=0;
            for(int k=1;k<=4;k++) {
                if(i>=k) z+=scores.traits[aa[i-k]][k>2];
                if(i+k<size()) z+=scores.traits[aa[i+k]][k>2];
            }
            bias[i]=expf(z*.85f);
        }
    }
};
} // namespace rw
