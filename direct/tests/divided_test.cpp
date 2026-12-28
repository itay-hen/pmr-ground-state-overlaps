// Reads lines "t x_0 ... x_q", prints ln exp(t[x_0..x_q]).
#include "../divided.hpp"
#include <cstdio>
#include <iostream>
#include <sstream>
#include <string>
int main() { std::string l; while (std::getline(std::cin,l)) { std::istringstream s(l); double t,a; s>>t; std::vector<double> x; while (s>>a) x.push_back(a); std::printf("%.17g\n",direct::log_divided(x.data(),int(x.size()),t)); } }
