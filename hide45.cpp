#include <algorithm>
#include <chrono>
#include <iomanip>
#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>

#if defined SOLVER
#include <ilcplex/ilocplex.h>
#endif

#include "table.hpp"

template<typename T>
string str_vector(const vector<T> &v, size_t i) {
   stringstream buf;

   buf << "[";
   for (auto el : v) {
      if (!i) {
         buf << "...  ";
         break;
      }

      buf << el << ", ";
      --i;
   }
   buf << "\b\b]";

   return buf.str();
}

void run_solver(string fn) {
   unsigned cd, freq, tot_freq = 0;
   vector<unsigned> codes, frequencies;

   ifstream fin(fn);
   for (auto i = 0; i < N; ++i) {
      if (fin.peek() == EOF) {
         cerr << "[ERROR] " << fn << " is not a valid file!" << endl;
         return;
      }

      fin >> cd >> freq;
      fin.ignore(256, '\n');

      codes.push_back(cd);
      frequencies.push_back(freq);
      tot_freq += freq;
   }
   fin.close();

   fn = fn.substr(fn.find_last_of("/")+1);
   fn = fn.substr(0, fn.find_last_of("."));

   vector<double> probabilities;
   for (auto freq : frequencies)
      probabilities.push_back(1.0 * freq / tot_freq);

   unsigned power = 0;
   int n = N;
   while (n >>= 1) {
      ++power;
   }

   auto default_prec = cout.precision();
   cout << "Sum of Frequencies: " << setw(10) << tot_freq << endl;
   cout << fixed << setprecision(10);
   cout << "Maximum Frequency:  " << setw(10) << frequencies.front()
         << " (" << 1.0 * frequencies.front() / tot_freq << ")" << endl;
   cout << "Minimum Frequency:  " << setw(10) << frequencies.back()
         << " (" << 1.0 * frequencies.back() / tot_freq << ")" << endl;
   cout << "Max Power:          " << setw(10) << power << endl;
   cout << setprecision(default_prec) << defaultfloat;

   cout << "--- o --- o ---" << endl;
#if defined SOLVER
   IloEnv env;
   ofstream out("solver.csv", ios_base::app);

   IloModel model(env);
   model.setName("Base45");

   IloArray<IloBoolVarArray> vars(env);
   IloExpr opt(env);

   for (auto i = 0; i < N; ++i) {
      IloBoolVarArray local_vars(env);

      for (auto j = 0; j < (int)power; ++j) {
         stringstream name;
         name << "x(" << codes[i] << "," << j << ")";

         IloBoolVar var(env, 0, 1, &name.str()[0]);
         opt += j * (int)frequencies[i] * var;

         local_vars.add(var);
      }

      vars.add(local_vars);
   }

   model.add(IloMaximize(env, opt, "bits"));
   opt.end();

   IloRangeArray cons(env);

   for (auto i = 0; i < N; ++i) {
      stringstream name;
      name << "unique(" << codes[i] << ")";

      IloRange con(env, 1, IloSum(vars[i]), 1, &name.str()[0]);

      model.add(con);
      cons.add(con);
   }

   IloExpr exp(env);
   for (auto i = 0; i < N; ++i) {
      for (auto j = 0; j < (int)power; ++j) {
         exp += ((1 << j) - 1) * vars[i][j];
      }
   }

   IloRange con(env, N, exp, N, "size");
   exp.end();

   model.add(con);
   cons.add(con);

   IloCplex cpx(model);
   //cpx.exportModel(&string(fn + ".lp")[0]);

   cpx.setParam(IloCplex::Param::RandomSeed, 42);

   cpx.setParam(IloCplex::Param::Threads, 6);
   cpx.setParam(IloCplex::Param::CPUmask, "3F");
   cpx.setParam(IloCplex::Param::Parallel, 1);

   cpx.setParam(IloCplex::Param::Preprocessing::Presolve, 0);
   cpx.setParam(IloCplex::Param::MIP::Tolerances::MIPGap, 1e-9);
   cpx.setParam(IloCplex::Param::MIP::Tolerances::AbsMIPGap, 0.99);

   auto start = std::chrono::steady_clock::now();

   cpx.solve();

   auto end = std::chrono::steady_clock::now();
   chrono::duration<double, std::milli> elapsed = end - start;

   cout << "--- o --- o ---" << endl;

   cout << "Time: " << elapsed.count() << " ms" << endl;
   cout << "Opt [scaled]: " << setprecision(10) << cpx.getObjValue() / tot_freq << endl;

   unsigned sum = 1 << 16;
   unsigned obj = 0;

   ofstream fout(&string(fn + ".sol")[0]);
   unsigned zeroed = N;
   for (auto i = 0; i < N; ++i) {
      for (auto j = 0; j < (int)power; ++j) {
         double val = cpx.getValue(vars[i][j]);

         if (val > 1e-6) {
            fout << codes[i] << "\t" << j << endl;

            sum += (1 << j) - 1;
            obj += j * frequencies[i];

            if (j) zeroed--;
         }
      }
   }
   fout << "Payload = " << obj << ", ";
   fout << obj*1.0/tot_freq << " better than 1 bit = " << tot_freq << ", ";
   fout << "zeroed Configs = " << zeroed << ", ";
   fout << "time = " << elapsed.count() << "ms" << endl;
   fout.close();

   cout << "Opt [raw]: " << obj << endl;
   cout << "Sum: " << sum << endl;
#elif defined GREEDY
   ofstream out("greedy.csv", ios_base::app);

   cout << "Greedy Algorithm running..." << endl;

   auto start = std::chrono::steady_clock::now();

   vector<unsigned> sol(N, 0);

   auto cmp = [&frequencies, &sol] (const unsigned &a, const unsigned &b) {
      unsigned spaceA = 1 << sol[a];
      unsigned spaceB = 1 << sol[b];

      unsigned valueA = spaceA < spaceB ? frequencies[a] * spaceB / spaceA : frequencies[a];
      unsigned valueB = spaceB < spaceA ? frequencies[b] * spaceA / spaceB : frequencies[b];

      return valueA < valueB || (valueA == valueB && spaceA < spaceB);
   };

   vector<unsigned> indices(N, 0);
   for (auto i = 0; i < N; ++i)
      indices[i] = i;

   make_heap(indices.begin(), indices.end(), cmp);

   unsigned size = 0;
   unsigned obj = 0;
   double cont = 0;
   bool opt = true;
   while (size < N) {
      pop_heap(indices.begin(), indices.end(), cmp);
      auto i = indices.back();

      if (size + (1 << sol[i]) > N) {
#if defined LOG
         cout << ">>> ";
         cout << i << " --- " << (1 << sol[i]) << " --- " << frequencies[i];
         cout << " <<<" << endl;
#endif
         if (opt) {
            double ratio = (double)(N - size) / (double)(1 << sol[i]);
            cont = obj + frequencies[i] * ratio;
         }

         opt = false;
         indices.pop_back();

         continue;
#if defined LOG
      } else {
         cout << i << " --- " << (1 << sol[i]) << " --- " << frequencies[i] << endl;
#endif
      }

      size += 1 << sol[i];
      obj += frequencies[i];
      sol[i]++;

      push_heap(indices.begin(), indices.end(), cmp);
   }

   auto end = std::chrono::steady_clock::now();
   chrono::duration<double, std::milli> elapsed = end - start;

   cout << "Greedy Algorithm done!" << endl;

   cout << "--- o --- o ---" << endl;

   cout << "Time: " << elapsed.count() << " ms" << endl;
   cout << "Opt [scaled]: " << setprecision(10) << 1.0 * obj / tot_freq << (opt ? "" : " [NON OPTIMAL]") << endl;
   cout << "Opt [raw]: " << obj << (opt ? "" : " [NON OPTIMAL]") << endl;

   if (!opt)
      cout << "Relax: " << cont << endl;

   unsigned sum = 1 << 16;

   ofstream fout(&string(fn + ".sol")[0]);
   unsigned zeroed = N;
   for (auto i = 0; i < N; ++i) {
      fout << codes[i] << "\t" << sol[i] << endl;

      sum += (1 << sol[i]) - 1;

      if (sol[i]) zeroed--;
   }
   fout << "Payload = " << obj << ", ";
   fout << obj*1.0/tot_freq << " better than 1 bit = " << tot_freq << ", ";
   fout << "zeroed Configs = " << zeroed << ", ";
   fout << "time = " << elapsed.count() << "ms" << endl;
   fout.close();

   cout << "Sum: " << sum << endl;
#elif defined LINEAR
   ofstream out("linear.csv", ios_base::app);

   cout << "Linear Algorithm running..." << endl;

   auto start = std::chrono::steady_clock::now();

   vector<unsigned> sol(N, 0);

   auto assignBits = [&frequencies] (int start, int last) {
      auto maxFreq = frequencies[start];
      auto howMany = 0;

      while ((maxFreq >= frequencies[last]) && (last > start)) {
         maxFreq -= frequencies[last--];
         howMany++;
      }

      return howMany;
   };

   unsigned howMany = 0;
	unsigned obj = 0;
	unsigned nbits = 1;
	unsigned last = N;
   for (auto i = 0; (i < (int)last) && (nbits > 0); ++i) {
      howMany = assignBits(i,last-1);

      if (howMany > 1) {
         //nbits = floor(log2(howMany));
         nbits = 0;
         while (howMany >>= 1) {
            ++nbits;
         }
         //howMany = (int)pow(2, nbits) - 2;
         howMany = (1u << nbits) - 2;
      } else {
         nbits = 1;
         howMany = 0;
      }

      last -= howMany;
      obj += nbits*frequencies[i];
      sol[i] = nbits;
	}

   auto end = std::chrono::steady_clock::now();
   chrono::duration<double, std::milli> elapsed = end - start;

   cout << "Linear Algorithm done!" << endl;

   cout << "--- o --- o ---" << endl;

   cout << "Time: " << elapsed.count() << " ms" << endl;
   cout << "Opt [scaled]: " << setprecision(10) << 1.0 * obj / tot_freq << endl;
   cout << "Opt [raw]: " << obj << endl;

   unsigned sum = 1 << 16;

   ofstream fout(&string(fn + ".sol")[0]);
   unsigned zeroed = N;
   for (auto i = 0; i < N; ++i) {
      fout << codes[i] << "\t" << sol[i] << endl;

      sum += (1 << sol[i]) - 1;

      if (sol[i]) zeroed--;
   }
   fout << "Payload = " << obj << ", ";
   fout << obj*1.0/tot_freq << " better than 1 bit = " << tot_freq << ", ";
   fout << "zeroed Configs = " << zeroed << ", ";
   fout << "time = " << elapsed.count() << "ms" << endl;
   fout.close();

   cout << "Sum: " << sum << endl;
#else
   #error "Must define SOLVER, GREEDY or LINEAR algorithm!"
#endif
#if defined SOLVER
   env.end();
#endif
   cout << "--- o --- o ---" << endl;

   auto bytes = compute(fn + ".sol");

   out << fn << "," << tot_freq << "," << obj << "," << elapsed.count() << ",";
   out << zeroed << "," << obj*1.0/tot_freq - 1.0 << "," << bytes << endl;
   out.close();
}

int main(int argc, char *argv[]) {
   if (argc < 2) {
      cout << "Usage: " << argv[0] << " fileName" << endl;

      return EXIT_FAILURE;
   }

   cout << "BEGIN" << endl;
   cout << "--- --- ---" << endl;

#if defined SOLVER
   try {
      run_solver(argv[1]);
   } catch (IloException& e) {
      cerr << "[ERROR] " << e.getMessage() << endl;
   }
#else
   run_solver(argv[1]);
#endif

   cout << "--- --- ---" << endl;
   cout << "END" << endl;

   return EXIT_SUCCESS;
}
