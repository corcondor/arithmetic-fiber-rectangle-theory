#include "switch.hpp"
int main(int argc,char**argv){
  auto p=parents(11);
  ofstream f(argc>1?argv[1]:"s11.bin",ios::binary);
  f.write((const char*)p.data(),p.size()*sizeof(U));
  return !f.good();
}
