#include <cstdint>
#include <iostream>
#include <filesystem>
#include <fstream>
#include <vector>
#include <zlib.h>

#define N 25589 // N = 45*45*45 - (1 << 16) = 25589

using namespace std;

unsigned compute(string fn) {
   unsigned seq, sol = 0;
   vector<unsigned> solution(1<<16, 0);

   ifstream fin(fn);
   unsigned zeros = 0;
   for (auto i = 0; i < N; ++i) {
      if (fin.peek() == EOF) {
         cerr << "[ERROR] " << fn << " is not a valid file!" << endl;
         return EXIT_FAILURE;
      }

      fin >> seq >> sol;

      if (!sol) {
         zeros++;
      }
      solution[seq] = sol;
   }
   fin.close();

   cout << "Input File: " << fn << endl;
   cout << "Zeroes = " << zeros << endl;
   cout << "Output Table: " << fn + ".bin" << endl;

   uint8_t res = 0;

   ofstream fout(fn + ".bin");
   for (auto i = 0; i < 1<<16; i+=2) {
      res = (solution[i]<<4) + solution[i+1];
      fout << res;
   }
   fout.close();

   cout << "--- o --- o ---" << endl;

   ifstream table(fn + ".bin", ios::binary);
   gzFile compressed = gzopen(&string(fn + ".bin.gz")[0], "wb9");

   std::vector<char> buffer(8192);
   while (table.read(buffer.data(), buffer.size()) || table.gcount() > 0) {
      int bytesRead = static_cast<int>(table.gcount());

      if (gzwrite(compressed, buffer.data(), bytesRead) != bytesRead) {
         gzclose(compressed);
         throw runtime_error("[ERROR] gzip problems!");
      }
   }

   gzclose(compressed);
   table.close();

   unsigned bytes = filesystem::file_size(fn + ".bin.gz");;

   cout << "Input Table: " << fn + ".bin" << endl;
   cout << "Bytes = " << bytes << endl;
   cout << "Output Table: " << fn + ".bin.gz" << endl;

   return bytes;
}
