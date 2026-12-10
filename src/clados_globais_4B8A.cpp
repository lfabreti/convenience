// GPL-3.0-or-later; experimental, no changes to installed ape/Convenience.
// [[Rcpp::plugins(cpp11)]]
#include <Rcpp.h>
#include "clados_core_4B8A.hpp"
// [[Rcpp::export]]
Rcpp::List cpp_4b8a_prop_part(Rcpp::List forest, int nTips) {
  clados4b8a::Counter counter(nTips);
  if(forest.size()<1 || forest.size()>INT_MAX) Rcpp::stop("floresta vazia/grande demais");
  for(R_xlen_t i=0;i<forest.size();++i) {
    if(i%128==0) Rcpp::checkUserInterrupt();
    Rcpp::List tr=forest[i];
    SEXP edge=tr["edge"];
    if(TYPEOF(edge)!=INTSXP || !Rf_isMatrix(edge)) Rcpp::stop("edge deve ser matriz inteira");
    Rcpp::IntegerMatrix e(edge);
    if(e.ncol()!=2) Rcpp::stop("edge deve ter duas colunas");
    int nn=Rcpp::as<int>(tr["Nnode"]);
    counter.tree(e.begin(),e.begin()+e.nrow(),e.nrow(),nn);
  }
  Rcpp::List out(counter.keys.size());
  for(size_t i=0;i<counter.keys.size();++i) out[i]=Rcpp::wrap(counter.decode(i));
  out.attr("number")=Rcpp::wrap(counter.counts);
  out.attr("class")="prop.part";
  return out;
}
