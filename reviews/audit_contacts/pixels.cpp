// reviews/audit_contacts/pixels.cpp
// Sum observed upper-triangular same-chromosome pixels at requested native bins.
#include <Rcpp.h>
#include <vector>
#include <cstdint>
#include <unordered_map>
using namespace Rcpp;

// [[Rcpp::export]]
NumericVector windows(IntegerVector x, IntegerVector y, NumericVector value,
                      IntegerVector first, IntegerVector second, int step, int flank) {
    if (x.size()!=y.size() || x.size()!=value.size() || first.size()!=second.size()) stop("bad lengths");
    NumericVector result(first.size());
    std::vector<std::unordered_map<int,std::vector<int>>> requested(50000);
    for (int k=0; k<first.size(); ++k) {
        if(first[k]%step || second[k]%step || second[k]-first[k]<2*flank*step) stop("bad coordinates");
        for(int a=-flank; a<=flank; ++a) for(int b=-flank;b<=flank;++b) {
            int row=first[k]/step+a;
            if(row<0 || row>=50000) stop("bad row");
            requested[row][second[k]+step*b].push_back(k);
        }
    }
    for (int i=0;i<x.size();++i) {
        if(x[i]>y[i] || x[i]<0 || x[i]>=step*50000 || x[i]%step || y[i]%step) stop("invalid pixel");
        const auto& row=requested[x[i]/step];
        if(row.empty()) continue;
        auto match=row.find(y[i]);
        if(match==row.end()) continue;
        for(int j:match->second) result[j]+=value[i];
    }
    return result;
}
