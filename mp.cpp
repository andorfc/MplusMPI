#include "m+.hpp"

//The bit counts below are compiled for several kinds of processors where the compiler can do that.  The best one is chosen when the program starts.
#if defined(__x86_64__) && defined(__linux__) && defined(__GNUC__) && !defined(__clang__) && __GNUC__ >= 8
#define FASTCOUNT __attribute__((target_clones("arch=icelake-server","popcnt","default")))
#else
#define FASTCOUNT
#endif

//Alleles that count at one step of the search, as bits.  Few are left once the core is large, then only the words with such alleles are visited.
struct Wanted
{
	vector<uint64_t> bits; //all words
	vector<int> at; //words with wanted alleles
	vector<int> end; //for each class of loci (AlleleBits::ClassMax) the end of its words in at
	bool few;
	
	void find(const AlleleBits& B)
	{
		at.clear(); end.clear();
		for (unsigned int k=0, i=0;k<B.ClassWords.size();++k)
		{
			for (;(int)i<B.ClassWords[k];++i) if (bits[i] != 0) at.push_back(i);
			end.push_back(at.size());
		}
		few = at.size() < bits.size()/8;
	}
};

FASTCOUNT static double CountAll(const uint64_t* a, const uint64_t* bits, const int* end, const int* ClassMax, int classes)
{
	double d = 0;
	int i = 0;
	for (int k=0;k<classes;++k)
	{
		long long n = 0;
		int e = end[k];
		for (;i<e;++i) n += __builtin_popcountll(a[i] & bits[i]);
		d += (double)n / ClassMax[k];
	}
	return d;
}

FASTCOUNT static double CountFew(const uint64_t* a, const uint64_t* bits, const int* at, const int* end, const int* ClassMax, int classes)
{
	double d = 0;
	int i = 0;
	for (int k=0;k<classes;++k)
	{
		long long n = 0;
		int e = end[k];
		for (;i<e;++i) n += __builtin_popcountll(a[at[i]] & bits[at[i]]);
		d += (double)n / ClassMax[k];
	}
	return d;
}

//number of wanted alleles that accession a has, each divided by the number of alleles at its locus
static double WantedDiversity(const uint64_t* a, const Wanted& W, const AlleleBits& B)
{
	int classes = B.ClassMax.size();
	if (W.few) return CountFew(a, W.bits.data(), W.at.data(), W.end.data(), B.ClassMax.data(), classes);
	return CountAll(a, W.bits.data(), B.ClassWords.data(), B.ClassMax.data(), classes);
}

//Diversity of a set of accessions, from the alleles that they have together.  The terms are added in the order of the loci, so that
//the result is the same number to the last digit whatever the storage.  Diversity is standardized (M+), AltDiversity the number of alleles (M).
static void CalculateDiversity(const vector<uint64_t>& have, const AlleleBits& B, double& Diversity, double& AltDiversity)
{
	if (B.loci == 0) { Diversity = -1; AltDiversity = -1; return; }
	double SADtemp = 0;
	long long M = 0;
	for (int i=0;i<B.loci;++i)
	{
		int from = B.start[i], left = B.MaxAlleles[i], n = 0;
		while (left>0)
		{
			int shift = from & 63, take = std::min(left, 64 - shift);
			uint64_t x = have[from >> 6] >> shift;
			if (take<64) x &= (1ULL << take) - 1;
			n += __builtin_popcountll(x);
			from += take; left -= take;
		}
		SADtemp = SADtemp + ( (double) n / (double) B.MaxAlleles[i] );
		M += n;
	}
	Diversity = SADtemp / B.loci;
	AltDiversity = M;
}

//alleles held by the accessions together
static void Combine(const vector<int>& Accessions, const AlleleBits& B, vector<uint64_t>& have)
{
	have.assign(B.words, 0);
	for (unsigned int j=0;j<Accessions.size();++j)
	{
		const uint64_t* a = B.of(Accessions[j]);
		for (int i=0;i<B.words;++i) have[i] |= a[i];
	}
}

void MakeBits(const vector<vector<vector<int> > >& AlleleByPopList, const vector<int>& MaxAllelesList, AlleleBits& B)
{
	B.accessions = AlleleByPopList.size();
	B.loci = MaxAllelesList.size();
	B.MaxAlleles = MaxAllelesList;
	B.start.assign(B.loci, 0);
	B.ClassMax.clear(); B.ClassWords.clear();
	vector<vector<int> > LociOfClass(B.loci == 0 ? 1 : 1 + *std::max_element(MaxAllelesList.begin(), MaxAllelesList.end()));
	for (int i=0;i<B.loci;++i) LociOfClass[MaxAllelesList[i]].push_back(i);
	B.words = 0;
	for (unsigned int k=1;k<LociOfClass.size();++k)
	{
		if (LociOfClass[k].empty()) continue;
		for (unsigned int i=0;i<LociOfClass[k].size();++i) B.start[LociOfClass[k][i]] = B.words*64 + i*k;
		B.words += (LociOfClass[k].size()*k + 63) / 64;
		B.ClassMax.push_back(k);
		B.ClassWords.push_back(B.words);
	}
	B.bits.assign((size_t)B.accessions*B.words, 0);
	vector<int> names;
	for (int i=0;i<B.loci;++i)
	{
		names.clear(); //the different alleles at this locus. After rarefaction their numbers can have gaps
		for (int j=0;j<B.accessions;++j) names.insert(names.end(), AlleleByPopList[j][i].begin(), AlleleByPopList[j][i].end());
		std::sort(names.begin(), names.end());
		names.erase(std::unique(names.begin(), names.end()), names.end());
		for (int j=0;j<B.accessions;++j)
		{
			for (unsigned int k=0;k<AlleleByPopList[j][i].size();++k)
			{
				int bit = B.start[i] + (std::lower_bound(names.begin(), names.end(), AlleleByPopList[j][i][k]) - names.begin());
				B.bits[(size_t)j*B.words + (bit >> 6)] |= 1ULL << (bit & 63);
			}
		}
	}
}

void BcastBits(AlleleBits& B)
{
	int n[4] = {B.accessions, B.loci, B.words, (int)B.ClassMax.size()};
	MPI_Bcast(n, 4, MPI_INT, 0, MPI_COMM_WORLD);
	B.accessions = n[0]; B.loci = n[1]; B.words = n[2];
	B.MaxAlleles.resize(n[1]); B.start.resize(n[1]); B.ClassMax.resize(n[3]); B.ClassWords.resize(n[3]);
	B.bits.resize((size_t)n[0]*n[2]);
	if (n[1] == 0) return;
	MPI_Bcast(&B.MaxAlleles[0], n[1], MPI_INT, 0, MPI_COMM_WORLD);
	MPI_Bcast(&B.start[0], n[1], MPI_INT, 0, MPI_COMM_WORLD);
	MPI_Bcast(&B.ClassMax[0], n[3], MPI_INT, 0, MPI_COMM_WORLD);
	MPI_Bcast(&B.ClassWords[0], n[3], MPI_INT, 0, MPI_COMM_WORLD);
	for (int i=0;i<n[0];++i) MPI_Bcast(&B.bits[(size_t)i*n[2]], n[2], MPI_UINT64_T, 0, MPI_COMM_WORLD); //by accession, a count must fit an int
}

void printProgBar( int percent)
{
	std::string bar;

	for(int i = 0; i < 50; i++){
		if( i < (percent/2)){
      		bar.replace(i,1,"=");
   		 }
    	else if( i == (percent/2)){
     		bar.replace(i,1,">");
    	}
    	else{
      		bar.replace(i,1," ");
   		 }
	}

  	std::cout<< "\r" "[" << bar << "] ";
  	std::cout.width( 3 );
  	std::cout<< percent << "% complete "<< std::flush;
}

//M+	
void mp(
	int MinCoreSize,
	int MaxCoreSize,
	int SamplingFreq,
	int NumReplicates,
	char* OutFilePath,
	std::mt19937_64& rng,
	std::string Kernel,
	const vector<int>& KernelAccessionIndex,
	const vector<int>& AccessionNameList,
	const AlleleBits& Active,
	const AlleleBits& Target,
	const vector<std::string>& FullAccessionNameList
	)	
{
	int nproc; MPI_Comm_size(MPI_COMM_WORLD, &nproc);  //Get the number of processes.
	int procid; MPI_Comm_rank(MPI_COMM_WORLD, &procid);  //Get the individual process ID.
	
	int rsteps = 1 + (MaxCoreSize - MinCoreSize) / SamplingFreq; //number of steps from MinCoreSize to MaxCoreSize
	int nreps = rsteps*NumReplicates; //number of rows in the output file
	const int NumStats = 10; //a result is 9 numbers and the row, then the members of the core
	
	//***MPI:  RECEIVE RESULTS AT MASTER 0, from any slave, in any order
	if ( procid == 0 ) 
	{
		vector<vector<double> > Results(nreps);
		vector<double> t(NumStats + MaxCoreSize);
		int percent = -1;
		for (int i=0;i<nreps;++i)
		{
			MPI_Status status;
			int n;
			MPI_Recv(&t[0], t.size(), MPI_DOUBLE, MPI_ANY_SOURCE, 0, MPI_COMM_WORLD, &status);
			MPI_Get_count(&status, MPI_DOUBLE, &n);
			Results[(int)t[9]].assign(t.begin(), t.begin() + n);
			
			//display progress
			int now = 100*( (double)(i+1)/nreps );
			if (now != percent) printProgBar(percent = now);
		}
		
		/*MPI: MASTER 0 WRITES OUTPUT*/
		ofstream output(OutFilePath); 
		output << "core size	random reference diversity	optimized reference diversity	random target diversity	optimized target diversity	alt random reference diversity	alt optimized reference diversity	alt random target diversity	alt optimized target diversity	core members" << "\n";
		for (int i=0;i<nreps;i++)
		{
			for (int j=0;j<9;++j) output << Results[i][j] << "	";
			output << "(";
			for (unsigned int j=NumStats;j<Results[i].size();j++)
				output << FullAccessionNameList[(int)Results[i][j]] << (j+1<Results[i].size() ? "," : ")\n");
		}
		output.close();
		if (!output) cout << "\nERROR:  Could not write all results to " << OutFilePath << ".\n";
	}//***MPI: END MASTER***/

	/***MPI:  SEND RESULTS FROM SLAVE PROCESSES***/
	else
	{
		//***MPI: figure out where to start and stop loop for each processor
		int count = nreps/(nproc-1); //p-1 assumes a master, i.e. one less processor than total
		int extra = nreps % (nproc-1);
		int start = (procid-1)*count + std::min(procid-1, extra); //procid-1 makes you start at 0, assumes master is p0
		int stop = start + count + (procid-1 < extra ? 1 : 0);

		//Differences between candidates are first found by counting bits, which is fast but may round differently.  Candidates that come
		//within Close of the best one are compared by CalculateDiversity.
		const double Close = 1e-9 + 4*std::numeric_limits<double>::epsilon()*Active.loci*Active.loci;
		const int w = Active.words;
		const unsigned int nk = KernelAccessionIndex.size();
		vector<uint64_t> have, once, twice, rest, trial(w), every(w, 0); //every: alleles held by any accession
		for (int j=0;j<Active.accessions;++j) for (int i=0;i<w;++i) every[i] |= Active.of(j)[i];
		Wanted want;
		want.bits.resize(w);
		vector<int> AccessionsInCore, TempList;
		vector<double> score;
		
		//iterate thru the relevant rows
		for (int rnr=start;rnr<stop;++rnr)
		{
			unsigned int r = MinCoreSize + ((rnr / NumReplicates) * SamplingFreq); //core size, int rounds to floor
			double best, StartingRandomActiveDiversity, StartingAltRandomActiveDiversity, RandomTargetDiversity, AltRandomTargetDiversity;
			double AltOptimizedActiveDiversity, OptimizedTargetDiversity, AltOptimizedTargetDiversity;
			
			//develop random starting core set: the kernel accessions, then accessions chosen randomly from the others
			AccessionsInCore = KernelAccessionIndex;
			TempList = AccessionNameList;
			//KernelAccessionIndex has been reverse sorted so you don't go outside range after automatic resize by .erase
			for (unsigned int i=0;i<nk;i++) TempList.erase(TempList.begin()+KernelAccessionIndex[i]);
			for (unsigned int i=nk;i<r;i++)
			{
				std::uniform_int_distribution<int> uni(0,TempList.size()-1); // define random number generator interval to select items from TempList
				int RandAcc = uni(rng); //rng is mt19937_64
				AccessionsInCore.push_back(TempList[RandAcc]);
				TempList.erase(TempList.begin()+RandAcc);
			}
	
			//calculate diversity from random selection at active and target loci
			Combine(AccessionsInCore, Active, have);
			CalculateDiversity(have, Active, StartingRandomActiveDiversity, StartingAltRandomActiveDiversity);
			best = StartingRandomActiveDiversity; //stays so if there is nothing to optimize
			AltOptimizedActiveDiversity = StartingAltRandomActiveDiversity;
			Combine(AccessionsInCore, Target, have);
			CalculateDiversity(have, Target, RandomTargetDiversity, AltRandomTargetDiversity);
			have.assign(w, 0);

			//BEGIN OPTIMIZATION.  If r = kernel size = MinCoreSize then do no optimization but still calculate all variables.
			//The diversity recovered during the prior iteration is that of the alleles in before.  Its value is worked out only when the
			//new core is not clearly better.
			vector<uint64_t> before(w, 0);
			double about = 0; //sum of the standardized diversity over loci, by counting bits
			while (r > nk)
			{
				//1. alleles held by at least one and by at least two members of the core
				once.assign(w, 0); twice.assign(w, 0);
				for (unsigned int j=0;j<r;++j)
				{
					const uint64_t* a = Active.of(AccessionsInCore[j]);
					for (int i=0;i<w;++i) { twice[i] |= once[i] & a[i]; once[i] |= a[i]; }
				}
				
				//2. go through all possible subsets of size r-1, noting which is best: the one without the accession whose own alleles count least.
				//If there is a kernel, do not swap out any of those accessions (they are the first nk items).
				for (int i=0;i<w;++i) want.bits[i] = once[i] & ~twice[i];
				want.find(Active);
				score.assign(r, 0);
				double least = std::numeric_limits<double>::max();
				for (unsigned int i=nk;i<r;i++)
				{
					score[i] = WantedDiversity(Active.of(AccessionsInCore[i]), want, Active);
					least = std::min(least, score[i]);
				}
				int drop = -1, similar = 0;
				for (unsigned int i=nk;i<r;i++) if (score[i] <= least + Close) { drop = i; ++similar; }
				if (similar > 1)
				{
					double d = 0, alt, top = 0, last = -1;
					for (unsigned int i=nk;i<r;i++)
					{
						if (score[i] > least + Close) continue;
						if (score[i] != 0 || last != 0) //accessions without an allele of their own all give the same
						{
							const uint64_t* a = Active.of(AccessionsInCore[i]);
							for (int z=0;z<w;++z) trial[z] = once[z] & ~(a[z] & ~twice[z]);
							CalculateDiversity(trial, Active, d, alt);
							last = score[i];
						}
						if (d >= top) { top = d; drop = i; } // >= allows sideways movement during hill climbing
					}
				}
				
				//3. list the accessions that are not in the subset, in random order
				AccessionsInCore.erase(AccessionsInCore.begin() + drop);
				vector<char> in(AccessionNameList.size(), 0);
				for (unsigned int j=0;j<AccessionsInCore.size();++j) in[AccessionsInCore[j]] = 1;
				TempList.clear();
				for (unsigned int j=0;j<in.size();++j) if (!in[j]) TempList.push_back(j);
				std::shuffle (TempList.begin(), TempList.end(), rng);
				
				//4. add the one that brings most
				Combine(AccessionsInCore, Active, rest);
				for (int i=0;i<w;++i) want.bits[i] = every[i] & ~rest[i];
				want.find(Active);
				score.resize(TempList.size());
				double most = 0;
				for (unsigned int k=0;k<TempList.size();k++)
				{
					score[k] = WantedDiversity(Active.of(TempList[k]), want, Active);
					most = std::max(most, score[k]);
				}
				int add = -1;
				similar = 0;
				for (unsigned int k=0;k<TempList.size();k++) if (score[k] >= most - Close) { add = TempList[k]; ++similar; }
				if (similar > 1)
				{
					double d = 0, alt, top = 0, last = -1;
					for (unsigned int k=0;k<TempList.size();k++)
					{
						if (score[k] < most - Close) continue;
						if (score[k] != 0 || last != 0) //accessions that add nothing all give the same
						{
							const uint64_t* a = Active.of(TempList[k]);
							for (int z=0;z<w;++z) trial[z] = rest[z] | a[z];
							CalculateDiversity(trial, Active, d, alt);
							last = score[k];
						}
						if (d >= top) { top = d; add = TempList[k]; } // >= allows sideways movement during hill climbing
					}
				}
				AccessionsInCore.push_back(add);
				for (int z=0;z<w;++z) have[z] = rest[z] | Active.of(add)[z];

				//5. if there has been no improvement from the prior iteration, you have reached the plateau and should exit the repeat
				want.bits = every;
				want.few = false;
				double now = WantedDiversity(have.data(), want, Active);
				if (now <= about + Close)
				{
					double StartingDiversity, alt;
					CalculateDiversity(have, Active, best, AltOptimizedActiveDiversity);
					CalculateDiversity(before, Active, StartingDiversity, alt);
					if (best == StartingDiversity) break;
					if (best < StartingDiversity) continue; //keep the better one for comparison
				}
				about = now;
				before = have;
			}

			//calculate diversity at target loci based upon the optimized core selection
			Combine(AccessionsInCore, Target, have);
			CalculateDiversity(have, Target, OptimizedTargetDiversity, AltOptimizedTargetDiversity);

			/***MPI: BUILD & SEND RESULTS VECTOR***/
			sort( AccessionsInCore.begin(), AccessionsInCore.end() );
			double stats[NumStats] = {(double)r, StartingRandomActiveDiversity, best, RandomTargetDiversity, OptimizedTargetDiversity,
				StartingAltRandomActiveDiversity, AltOptimizedActiveDiversity, AltRandomTargetDiversity, AltOptimizedTargetDiversity, (double)rnr};
			vector<double> resvec(stats, stats + NumStats);
			resvec.insert(resvec.end(), AccessionsInCore.begin(), AccessionsInCore.end());
			MPI_Send(&resvec[0], resvec.size(), MPI_DOUBLE, 0, 0, MPI_COMM_WORLD);
		} //end for loop over rows
	} //***MPI:  END SEND
}
