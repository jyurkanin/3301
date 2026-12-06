#include <cstdio>
#include "sha512.hpp"
int main() { std::string s = "abc"; auto h = sha::sha512(std::vector<uint8_t>(s.begin(), s.end()));
  std::printf("%s\n%s\n", sha::hex(h).c_str(), "ddaf35a193617abacc417349ae20413112e6fa4e89a97ea20a9eeee64b55d39a2192992a274fc1a836ba3c23a3feebbd454d4423643ce80e2a9ac94fa54ca49f");
  std::vector<uint8_t> big(1000, 'a'); std::printf("%s\n", sha::hex(sha::sha512(big)).substr(0, 32).c_str()); }
