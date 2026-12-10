// Etapa 4B.3: indice de splits com bitsets binarios.
// Integrated into the package; compiled at installation.
// O indice pertence apenas ao processo R corrente e e liberado pelo XPtr.
// [[Rcpp::plugins(cpp11)]]
#include <Rcpp.h>
#include <unordered_map>
#include <vector>
#include <string>
#include <algorithm>
#include <functional>
#include <utility>
#include <stdint.h>
#include <climits>
using namespace Rcpp;

struct SplitIndex4B3 {
  int ntip;
  int nbytes;
  std::unordered_map<std::string,int> ids;
  explicit SplitIndex4B3(int n) : ntip(n), nbytes((n+7)/8) {}
};

// [[Rcpp::export]]
SEXP cpp_4b3_create_index(Rcpp::List eligible, int ntip) {
  if (ntip < 2 || ntip > 1000000)
    Rcpp::stop("ntip fora do limite para o indice 4B3");
  Rcpp::XPtr<SplitIndex4B3> p(new SplitIndex4B3(ntip), true);
  p->ids.reserve(static_cast<size_t>(eligible.size() * 1.5) + 16);
  for (R_xlen_t i=0; i<eligible.size(); ++i) {
    Rcpp::IntegerVector tips = Rcpp::as<Rcpp::IntegerVector>(eligible[i]);
    std::string key(static_cast<size_t>(p->nbytes), '\0');
    for (int x : tips) {
      if (x < 1 || x > ntip)
        Rcpp::stop("Indice de terminal invalido na biparticao elegivel");
      const int bit = x-1;
      key[static_cast<size_t>(bit >> 3)] = static_cast<char>(
        static_cast<unsigned char>(key[static_cast<size_t>(bit >> 3)]) |
        static_cast<unsigned char>(1u << (bit & 7)));
    }
    const auto inserted = p->ids.emplace(key, static_cast<int>(i + 1));
    if (!inserted.second)
      Rcpp::stop("Colisao ou duplicacao de biparticao no indice C++");
  }
  return p;
}

// Retorna indices 1-based APENAS de splits elegiveis presentes nesta arvore.
// Processa a matriz de arestas diretamente, sem reconstruir um objeto prop.part.
// [[Rcpp::export]]
Rcpp::IntegerVector cpp_4b3_tree_hits(SEXP index_ptr,
                                      Rcpp::IntegerMatrix edge,
                                      Rcpp::IntegerVector map) {
  Rcpp::XPtr<SplitIndex4B3> idx(index_ptr);
  const int ntip = idx->ntip;
  if (map.size() != ntip)
    Rcpp::stop("Mapeamento de terminais tem tamanho inesperado");
  std::vector<unsigned char> seen_tip(static_cast<size_t>(ntip), 0);
  for (int k=0; k<ntip; ++k) {
    const int x=map[k];
    if (x<1 || x>ntip || seen_tip[static_cast<size_t>(x-1)]++)
      Rcpp::stop("Mapeamento de terminais invalido ou duplicado");
  }
  if (edge.ncol()!=2 || edge.nrow()<1)
    Rcpp::stop("Matriz de arestas invalida");
  const int ne=edge.nrow();
  int maxnode=ntip;
  for (int k=0; k<ne; ++k) {
    int u=edge(k,0), v=edge(k,1);
    if (u<=ntip || v<=0 || u==v)
      Rcpp::stop("Aresta invalida: o pai deve ser um no interno");
    maxnode=std::max(maxnode,std::max(u,v));
  }
  if (maxnode>ntip+ne+1)
    Rcpp::stop("Numeracao de nos inesperada");
  std::vector<std::vector<int>> children(static_cast<size_t>(maxnode+1));
  std::vector<int> indegree(static_cast<size_t>(maxnode+1),0);
  std::vector<unsigned char> isparent(static_cast<size_t>(maxnode+1),0);
  for (int k=0; k<ne; ++k) {
    int u=edge(k,0),v=edge(k,1);
    children[static_cast<size_t>(u)].push_back(v);
    isparent[static_cast<size_t>(u)]=1;
    if (++indegree[static_cast<size_t>(v)]>1)
      Rcpp::stop("Arvore com no filho de mais de um pai");
  }
  int root=0;
  for (int u=ntip+1; u<=maxnode; ++u) {
    if (isparent[static_cast<size_t>(u)] && indegree[static_cast<size_t>(u)]==0) {
      if (root!=0) Rcpp::stop("Arvore com mais de uma raiz");
      root=u;
    }
  }
  if (root==0) Rcpp::stop("Raiz nao encontrada");
  const size_t nb=static_cast<size_t>(idx->nbytes);
  std::vector<std::string> mask(static_cast<size_t>(maxnode+1), std::string(nb,'\0'));
  std::vector<unsigned char> state(static_cast<size_t>(maxnode+1),0);
  std::vector<int> hits;
  hits.reserve(static_cast<size_t>(ntip));
  for (int u=1; u<=ntip; ++u) {
    const int bit=map[u-1]-1;
    mask[static_cast<size_t>(u)][static_cast<size_t>(bit >> 3)] = static_cast<char>(1u << (bit&7));
    state[static_cast<size_t>(u)]=2;
  }
  std::function<void(int)> dfs=[&](int u) {
    if (state[static_cast<size_t>(u)]==1)
      Rcpp::stop("Ciclo na arvore");
    if (state[static_cast<size_t>(u)]==2) return;
    state[static_cast<size_t>(u)]=1;
    if (children[static_cast<size_t>(u)].empty())
      Rcpp::stop("No interno sem descendentes");
    for (int v : children[static_cast<size_t>(u)]) {
      dfs(v);
      const std::string &sub=mask[static_cast<size_t>(v)];
      std::string &dest=mask[static_cast<size_t>(u)];
      for (size_t b=0; b<nb; ++b)
        dest[b]=static_cast<char>(static_cast<unsigned char>(dest[b]) |
                                  static_cast<unsigned char>(sub[b]));
    }
    state[static_cast<size_t>(u)]=2;
    auto it=idx->ids.find(mask[static_cast<size_t>(u)]);
    if (it!=idx->ids.end()) hits.push_back(it->second);
  };
  dfs(root);
  for (int k=0; k<ne; ++k)
    if (state[static_cast<size_t>(edge(k,1))]!=2)
      Rcpp::stop("Aresta desconectada da raiz");
  std::sort(hits.begin(),hits.end());
  hits.erase(std::unique(hits.begin(),hits.end()),hits.end());
  return Rcpp::wrap(hits);
}


