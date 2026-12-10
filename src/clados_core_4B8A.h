// 4B.8A: independent implementation of ordered rooted clade counting.
// GPL-3.0-or-later. Bitset approach follows the project 4B.3 design.
#ifndef CLADOS_CORE_4B8A_HPP
#define CLADOS_CORE_4B8A_HPP
#include <algorithm>
#include <climits>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>
namespace clados4b8a {
struct Counter {
  int tips, bytes, trees = 0;
  std::unordered_map<std::string, size_t> index;
  std::vector<std::string> keys;
  std::vector<int> counts;
  explicit Counter(int n) : tips(n), bytes(0) {
    if (n<2 || n>1000000) throw std::runtime_error("ntip fora do dominio piloto");
    bytes=(n+7)/8;
  }
  void add(const std::string& key) {
    auto result=index.emplace(key,keys.size());
    if (result.second) { keys.push_back(key); counts.push_back(1); }
    else { auto &count=counts[result.first->second];
      if (count==INT_MAX) throw std::runtime_error("overflow de contagem");
      ++count;
    }
  }
  // Arestas em colunas, sem supor ordem de percurso. Processa folhas -> raiz.
  // IDs internos canonicos ape: ntip+1 (raiz) ate ntip+Nnode.
  void tree(const int* p,const int* c,int ne,int ni) {
    if(ni<1 || ni>=tips || ne!=tips+ni-1 || trees==INT_MAX)
      throw std::runtime_error("numero de nos/arestas fora do dominio piloto");
    if(trees==0 && ni<2) throw std::runtime_error("primeira arvore sem clados nao triviais: fora do piloto");
    int nn=tips+ni, root=tips+1;
    std::vector<int> parent(nn+1,0), pending(nn+1,0), queue;
    for(int e=0;e<ne;++e) {
      int a=p[e], b=c[e];
      if(a<=tips || a>nn || b<1 || b>nn || a==b || b==root || parent[b])
        throw std::runtime_error("aresta ou parentagem invalida");
      parent[b]=a; ++pending[a];
    }
    for(int v=1;v<=nn;++v) {
      if(v!=root && parent[v]==0) throw std::runtime_error("no sem pai");
      if(v>tips && pending[v]<2) throw std::runtime_error("no unario/sem filhos: fora do piloto");
    }
    // Buffer unico por arvore; chaves binarias de tamanho fixo, incluindo zeros.
    std::vector<unsigned char> bits(static_cast<size_t>(nn+1)*bytes,0);
    queue.reserve(nn);
    for(int v=1;v<=tips;++v) {
      bits[static_cast<size_t>(v)*bytes+(v-1)/8]=static_cast<unsigned char>(1u<<((v-1)%8));
      queue.push_back(v);
    }
    for(size_t q=0;q<queue.size();++q) {
      int v=queue[q], a=parent[v];
      if(!a) continue;
      size_t src=static_cast<size_t>(v)*bytes, dst=static_cast<size_t>(a)*bytes;
      for(int k=0;k<bytes;++k) bits[dst+k]|=bits[src+k];
      if(--pending[a]==0) queue.push_back(a);
    }
    if(queue.size()!=static_cast<size_t>(nn) || queue.back()!=root)
      throw std::runtime_error("arvore desconectada/ciclica");
    // Ordem de primeira ocorrencia, por ID interno crescente, nao pela hash.
    // A raiz e o primeiro clado e ocorre uma vez em cada arvore.
    for(int v=root;v<=nn;++v) {
      const char* begin=reinterpret_cast<const char*>(bits.data()+static_cast<size_t>(v)*bytes);
      add(std::string(begin,static_cast<size_t>(bytes)));
    }
    ++trees;
  }
  std::vector<int> decode(size_t i) const {
    const auto& key=keys.at(i); std::vector<int> out;
    for(int v=0;v<tips;++v)
      if(static_cast<unsigned char>(key[v/8]) & (1u<<(v%8))) out.push_back(v+1);
    return out;
  }
};
}
#endif
