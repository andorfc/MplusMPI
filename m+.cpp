#include "m+.hpp"

/***************FUNCTIONS*****************/


vector<std::string> MySetKernel(char* KerFilePath)
{
	//declare variables
	std::string foo;
	vector<std::string> KernelAccessionList;
	
	//add mandatory accessions to list
	std::ifstream infile;
	infile.open(KerFilePath);
        while( !infile.eof() ) // To get all the lines.
       {
	        std::getline (infile, foo); // Saves the line in foo.
	        if (foo == "") break; //get out of while when foo string is empty
	        KernelAccessionList.push_back(foo);
	    }

	return KernelAccessionList;
}

//report an error once, stop all processes
void Quit(int procid, std::string msg)
{
	if (procid == 0) cout << "\nERROR:  " << msg << "  Quitting...\n\n" << std::flush;
	MPI_Barrier(MPI_COMM_WORLD);
	MPI_Finalize();
	exit (EXIT_FAILURE);
}

//cut the next word (separated by white space) out of p..end, returns false at the end of the line
static inline bool NextWord(const char*& p, const char* end, const char*& word, size_t& len)
{
	while (p<end && (*p==' ' || (*p>='\t' && *p<='\r'))) ++p;
	if (p==end) return false;
	word = p;
	if (p+1<end && (p[1]==' ' || p[1]=='\t')) { len = 1; ++p; return true; }
	while (p<end && !(*p==' ' || (*p>='\t' && *p<='\r'))) ++p;
	len = p - word;
	return true;
}

int MyProcessVarFile(char* VarFileBuffer, vector<int>& AllColumnIDList, vector<std::string>& AllLociNameList, vector<int>& ActiveColumnIDList, vector<std::string>& ActiveLociNameList, vector<int>& TargetColumnIDList, vector<std::string>& TargetLociNameList, vector<vector<int> >& ColKeyToAllAlleleByPopList, vector<int>& ReferenceOrTargetKey, vector<int>& PloidyList, vector<std::string>& UniqLociNameList, std::string& Error)
{
	unsigned int k;
	int i=0; // i is the row number

	const char* p = VarFileBuffer;
	const char* last = p + strlen(p);
	while (p<last) //cycle line by line
	{
		const char* end = (const char*)memchr(p, '\n', last-p);
		if (end == NULL) end = last;
		const char* w[4]; size_t n[4]; int words = 0;
		while (words<4 && NextWord(p, end, w[words], n[words])) ++words;
		p = end + 1;
		if (words == 0) continue; //omit blank lines
		
		//identify active columns with qualitative data, classify those as reference or target
		if (words == 4 && n[1] == 1 && *w[1] == '2') //column holds qualitative data
		{
			std::string locus(w[0], n[0]);
			AllColumnIDList.push_back(i);
			AllLociNameList.push_back(locus);
			bool r1 = (n[2]==1 && *w[2]=='1'), r0 = (n[2]==1 && *w[2]=='0'), t1 = (n[3]==1 && *w[3]=='1'), t0 = (n[3]==1 && *w[3]=='0');
			if (r1 && t0) //reference variable
			{
				ActiveColumnIDList.push_back(i);
				ActiveLociNameList.push_back(locus);
			}
			else if (r0 && t1)  //target variable
			{
				TargetColumnIDList.push_back(i);
				TargetLociNameList.push_back(locus);
			}
		}
		i++;
	}
	
	//list unique loci in order of appearance, the columns that belong to each, and whether they are reference(0) or target(1)
	std::unordered_map<std::string,int> seen;
	std::unordered_set<int> targets(TargetColumnIDList.begin(), TargetColumnIDList.end());
	int loc = -1;
	for (k=0;k<AllLociNameList.size();++k)
	{
		int kind = targets.count(AllColumnIDList[k]) ? 1 : 0;
		bool same = (k>0 && AllLociNameList[k] == AllLociNameList[k-1]); //the columns of a locus usually follow each other
		std::unordered_map<std::string,int>::iterator it = same ? seen.end() : seen.find(AllLociNameList[k]);
		if (!same && it == seen.end())
		{
			loc = UniqLociNameList.size();
			seen[AllLociNameList[k]] = loc;
			UniqLociNameList.push_back(AllLociNameList[k]);
			ColKeyToAllAlleleByPopList.push_back(vector<int>());
			ReferenceOrTargetKey.push_back(kind);
			PloidyList.push_back(0);
		}
		else if (!same) loc = it->second;
		if (ReferenceOrTargetKey[loc] != kind)
		{
			Error = "Some loci are described as both reference and target.  Please check your var file.";
			return 1;
		}
		ColKeyToAllAlleleByPopList[loc].push_back(AllColumnIDList[k]);
		PloidyList[loc]++;
	}
	return 0;
}

//quickly reads a large .dat file into a memory buffer
char * MyBigRead(char* DatFilePath)
{
	FILE * pFile;
	unsigned long long lSize;
	char * buffer;
	size_t result;

	pFile = fopen ( DatFilePath , "r" );
	if (pFile==NULL) {fputs ("File error",stderr); exit (1);}

	// obtain file size:
	fseek (pFile , 0 , SEEK_END);
	lSize = ftell (pFile);
	rewind (pFile);

	// allocate memory to contain the whole file:
	buffer = (char*) malloc (sizeof(char)*(lSize+1));
	if (buffer == NULL) {fputs ("Memory error",stderr); exit (2);}

	// copy the file into the buffer:
	result = fread (buffer,1,lSize,pFile);
	if (result != lSize) {fputs ("Reading error",stderr); exit (3);}

	buffer[lSize] = '\0'; //terminate, buffer is used as a C string
	fclose (pFile);
	return buffer;
}

//moves the alleles of all loci into subsets containing reference or target loci only
int MyReduceToRef(vector<vector<vector<int> > >& AllAlleleByPopList, const vector<int>& ReferenceOrTargetKey, vector<vector<vector<int> > >& ActiveAlleleByPopList, vector<vector<vector<int> > >& TargetAlleleByPopList)
{
	ActiveAlleleByPopList.resize(AllAlleleByPopList.size());
	TargetAlleleByPopList.resize(AllAlleleByPopList.size());
	for (unsigned int i=0;i<AllAlleleByPopList.size();++i) //iterate thru populations
	{
		for (unsigned int j=0;j<AllAlleleByPopList[i].size();++j) //iterate thru loci
		{
			vector<vector<int> >& to = (ReferenceOrTargetKey[j] == 0) ? ActiveAlleleByPopList[i] : TargetAlleleByPopList[i];
			to.push_back(vector<int>());
			to.back().swap(AllAlleleByPopList[i][j]);
		}
	}
	return 0;
}

//Reads the data matrix in one pass over the text.  Alleles are numbered from 0 at each locus, in the order in which they are met.
//Rarify == "yes": AllAlleleByPopList keeps every allele copy (without missing data), otherwise the different alleles of each
//population and locus, sorted.  AllAlleles (every copy, with missing data as -9999) is filled only if KeepAll is true (for A*).
int MyProcessDatFile(char* DatFileBuffer, const vector<int>& AllColumnIDList, const vector<vector<int> >& ColKeyToAllAlleleByPopList, vector<vector<vector<int> > >& AllAlleleByPopList, vector<std::string>& FullAccessionNameList, vector<int>& PopSizes, vector<int>& AllAlleles, unsigned int& row, bool KeepAll, std::string Rarify, std::string& Error)
{
	//lines as pairs (start, length), without blank lines
	vector<std::pair<const char*, size_t> > lines;
	const char* p = DatFileBuffer;
	const char* last = p + strlen(p);
	while (p<last)
	{
		const char* end = (const char*)memchr(p, '\n', last-p);
		if (end == NULL) end = last;
		const char* q = p; const char* w; size_t n;
		if (NextWord(q, end, w, n)) lines.push_back(std::make_pair(p, (size_t)(end-p)));
		p = end + 1;
	}
	row = lines.size();
	if (row == 0) { Error = "The dat file has no rows."; return 1; }
	
	//sort lines so that individuals from the same population are consecutive
	std::sort(lines.begin(), lines.end(), [](const std::pair<const char*, size_t>& a, const std::pair<const char*, size_t>& b)
	{
		int c = memcmp(a.first, b.first, std::min(a.second, b.second));
		return c != 0 ? c < 0 : a.second < b.second;
	});

	//locus of each column, -1 = not used
	unsigned int NumLoci = ColKeyToAllAlleleByPopList.size();
	unsigned int ncol = 0;
	for (unsigned int i=0;i<AllColumnIDList.size();++i) if ((unsigned int)AllColumnIDList[i] + 1 > ncol) ncol = AllColumnIDList[i] + 1;
	vector<int> LocusOfColumn(ncol, -1);
	for (unsigned int i=0;i<NumLoci;++i) for (unsigned int j=0;j<ColKeyToAllAlleleByPopList[i].size();++j) LocusOfColumn[ColKeyToAllAlleleByPopList[i][j]] = i;

	//An allele name of up to 8 characters is compared as one 64 bit number.  Longer names get a number of their own that no text has.
	vector<vector<uint64_t> > AllelesEncountered(NumLoci);
	std::unordered_map<std::string,uint64_t> LongNames;
	const uint64_t LongMark = 0xFFFFFFFF00000000ULL;
	vector<unsigned char> OneCharacter((size_t)NumLoci*128, 255); //number of an allele with a name of one character, 255 = not met yet
	uint64_t Missing = 0; memcpy(&Missing, "9999", 4);

	vector<uint64_t> Seen; //non-rarefied data: alleles 0-63 of each locus in the current population as bits
	vector<int> codes(KeepAll ? ncol : 0);
	bool all = (Rarify == "yes");
	std::string OldPopID;
	if (KeepAll) AllAlleles.reserve((size_t)row*AllColumnIDList.size());

	for (unsigned int r=0;r<=row;++r)
	{
		const char* q = NULL; const char* end = NULL; const char* w = NULL; size_t n = 0;
		if (r<row) { q = lines[r].first; end = q + lines[r].second; NextWord(q, end, w, n); }
		if (r == row || r == 0 || OldPopID.size() != n || memcmp(OldPopID.data(), w, n) != 0) //the population changes
		{
			if (r>0 && !all) //finish the last one: sorted lists of different alleles
			{
				vector<vector<int> >& pop = AllAlleleByPopList.back();
				for (unsigned int k=0;k<NumLoci;++k)
				{
					vector<int> v; v.reserve(__builtin_popcountll(Seen[k]) + pop[k].size());
					for (uint64_t x=Seen[k];x;x&=x-1) v.push_back(__builtin_ctzll(x));
					std::sort(pop[k].begin(), pop[k].end());
					v.insert(v.end(), pop[k].begin(), std::unique(pop[k].begin(), pop[k].end()));
					pop[k].swap(v);
				}
			}
			if (r == row) break;
			OldPopID.assign(w, n);
			FullAccessionNameList.push_back(OldPopID);
			PopSizes.push_back(0);
			AllAlleleByPopList.push_back(vector<vector<int> >(NumLoci));
			Seen.assign(NumLoci, 0);
		}
		PopSizes.back()++;
		vector<vector<int> >& pop = AllAlleleByPopList.back();

		unsigned int c = 0;
		do //go thru the columns, the first is the population name
		{
			int l = LocusOfColumn[c];
			if (l < 0) continue;
			if (n == 1 && !KeepAll && !all && *w > 0) //the quick way for the most common case
			{
				unsigned char a = OneCharacter[(size_t)l*128 + *w];
				if (a < 64) { Seen[l] |= 1ULL << a; continue; }
			}
			uint64_t key = 0;
			if (n <= 8) memcpy(&key, w, n);
			else
			{
				uint64_t& id = LongNames[std::string(w, n)];
				if (id == 0) id = LongMark | LongNames.size();
				key = id;
			}
			if (key == Missing) { if (KeepAll) codes[c] = -9999; continue; }
			vector<uint64_t>& known = AllelesEncountered[l];
			unsigned int a = 0;
			while (a<known.size() && known[a] != key) ++a;
			if (a == known.size()) known.push_back(key);
			if (n == 1 && *w > 0 && a < 64) OneCharacter[(size_t)l*128 + *w] = a;
			if (KeepAll) codes[c] = a;
			if (all) pop[l].push_back(a);
			else if (a<64) Seen[l] |= 1ULL << a;
			else pop[l].push_back(a);
		} while (++c<ncol && NextWord(q, end, w, n));
		
		if (c<ncol)
		{
			stringstream e; e << "Accession " << OldPopID << " has a row with " << c << " columns in the dat file, the var file needs " << ncol << ".";
			Error = e.str();
			return 1;
		}
		if (KeepAll) for (unsigned int k=0;k<NumLoci;++k) for (unsigned int j=0;j<ColKeyToAllAlleleByPopList[k].size();++j) AllAlleles.push_back(codes[ColKeyToAllAlleleByPopList[k][j]]);
	}
	return 0;
}

vector<unsigned int> Mysss(const vector<vector<vector<int> > >& AlleleByPopList)
{
	vector<unsigned int> sss;
	unsigned int s;
	for (unsigned int i=0;i<AlleleByPopList[0].size();++i)
	{
		//find the smallest non-zero sample (~= smallest pop size) for current locus, must look at all loci due to missing data
		s = std::numeric_limits<int>::max(); //set initial s to largest integer possible
		for (unsigned int j=0;j<AlleleByPopList.size();j++)
		{
			//test whether current sample size is lowest so far
			if (AlleleByPopList[j][i].size() <= s) s = AlleleByPopList[j][i].size();
			if (s == 0) break;
			//below does not allow s=0
			//if (ActiveAlleleByPopList[j][i].size() == 0) continue;
			//else if (ActiveAlleleByPopList[j][i].size() <= s) s = ActiveAlleleByPopList[j][i].size();
		}
		sss.push_back(s);  //add the smallest non-zero sample size for this locus to the list of such things.
	}
	return sss;
}

//returns maximum number of alleles possible at each locus for active and target
vector<int> MyGetMaxs(const vector<vector<vector<int> > >& AlleleByPopList)
{
	vector<int> MaxAllelesList;
	vector<int> v;
	for (unsigned int i=0;i<AlleleByPopList[0].size();++i)
	{
		v.clear();
		for (unsigned int j=0;j<AlleleByPopList.size();j++) v.insert(v.end(), AlleleByPopList[j][i].begin(), AlleleByPopList[j][i].end());
		std::sort(v.begin(), v.end());
		MaxAllelesList.push_back(std::unique(v.begin(), v.end()) - v.begin());
	}
	return MaxAllelesList;
}

vector<int> MySubSampleData(vector<int> bb, unsigned int s, std::mt19937_64& rng)
{
	//bb is the incoming vector<int> of alleles
	//s is the non-zero minimum sample size at the locus, for rarefaction
	vector<int> aa; //rarefied vector<int> of alleles
	
	std::shuffle(bb.begin(), bb.end(), rng); //shuffle the order of the alleles so that a random sample of sss alleles can be taken for rarefaction

	for (unsigned int k=0;k<s;++k)
	{
		aa.push_back(bb[k]); //place alleles into set to eliminate redundancies, sample no more than sss[i] alleles per population
	}
	return aa;
}

//subsamples Active(Target)AlleleByPopList, reducing to smallest non-zero sample size.  Done by the master, the result is passed on by BcastBits.
void MyRarifyData(vector<vector<vector<int> > >& AlleleByPopList, const vector<unsigned int>& sv, std::mt19937_64& rng)
{
	for (unsigned int i=0;i<AlleleByPopList.size();++i)
		for (unsigned int j=0;j<AlleleByPopList[0].size();++j)
			AlleleByPopList[i][j] = MySubSampleData(AlleleByPopList[i][j], sv[j], rng);
}

//stops all processes if the master has found an error.  The others sleep until the master gets here, otherwise they would
//use its processor while they wait.
void Check(int procid, std::string Error)
{
	int n = Error.size();
	if (procid == 0)
	{
		int nprocs; MPI_Comm_size(MPI_COMM_WORLD, &nprocs);
		for (int i=1;i<nprocs;++i) MPI_Send(&n, 1, MPI_INT, i, 0, MPI_COMM_WORLD);
	}
	else
	{
		int ready = 0;
		while (true)
		{
			MPI_Iprobe(0, 0, MPI_COMM_WORLD, &ready, MPI_STATUS_IGNORE);
			if (ready) break;
			usleep(1000);
		}
		MPI_Recv(&n, 1, MPI_INT, 0, 0, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
	}
	if (n>0) Quit(procid, Error);
}

bool fileExists(const char *fileName)
{
    ifstream infile(fileName);
    return infile.good();
}

vector<int> MyRemoveTargetAlleles(vector<int> AllAlleles, vector<int> AllColumnIDList, vector<int> TargetColumnIDList)
{
	std::unordered_set<int> targets(TargetColumnIDList.begin(), TargetColumnIDList.end());
	unsigned int checker, j;
	size_t i=0;
	vector<int> AllRefAlleles;
	
	while (i<AllAlleles.size())
	{
		j=0;
		while (j<AllColumnIDList.size()) //this routine follows along, mapping column ids to target or, implicitly, reference
		{
			checker = AllColumnIDList[j];		
			if(targets.count(checker)) 
			{
				// TargetColumnIDList contains checker
				++j;
				++i;
			} 
			else 
			{
				//TargetColumnIDList does not contain checker
				AllRefAlleles.push_back(AllAlleles[i]);
				++j;
				++i;
			}
		}
	}
	return AllRefAlleles;
}	

//places a continuous string of alleles into a 2d vector with samples as rows
void MyMakeRefAllelesIntoRows(vector<int> AllRefAlleles, vector<std::string> ActiveLociNameList, vector<vector<int> >& RefAllelesIntoRows)
{
	unsigned int j; //counts items per row
	unsigned int i=0, k=0; //k is the row number
	while (i<AllRefAlleles.size())
	{
		j=0;
		while (j<ActiveLociNameList.size()) //keeps track of the number of alleles traversed before setting the next row
		{
			RefAllelesIntoRows[k][j] = AllRefAlleles[i];
			++i;
			++j;
		}
		++k;
	}
}	

//remove columns of data to make 2d vector of alleles by locus 
void MyMakeRefAllelesByLocus(vector<vector<int> > RefAllelesIntoRows, vector<string> ActiveLociNameList, vector<std::pair<std::string, vector<int> > >& RefAllelesByLocus)
{
	vector<std::pair<std::string, vector<int> > > lola;
	std::pair<std::string, vector<int> > la; //locus name, allele list pair
	
	unsigned int i, k;
	int locindex;
	std::string locname;
	std::unordered_map<std::string,int> where;
	for (i=0;i<ActiveLociNameList.size();++i)
	{
		locname = ActiveLociNameList[i];
		//test whether the list of locus names/alleles already contains this locus
		locindex = -1; //default value will cause an error if not explicitly set
		std::unordered_map<std::string,int>::iterator f = where.find(locname);
		if (f != where.end()) locindex = f->second; //there is already data for that locus
		if (locindex == -1)  //locname not found, add a pair
		{
			locindex = lola.size(); 
			lola.push_back(la);//add an empty pair onto the vector of loci
			lola[locindex].first = locname;
			where[locname] = locindex;
		}
		
		//add the column of data defined by locname to the appropriate pair.second, defined by locindex in lola
		for (k=0;k<RefAllelesIntoRows.size();++k)
		{
			int al = RefAllelesIntoRows[k][i];
			if (al != -9999) lola[locindex].second.push_back(al); //ignore missing data
		}
	}
	
	//update RefAllelesByLocus
	RefAllelesByLocus = lola;

/*	//print out each locus name followed by all the alleles found within it
		vector<int> foo;
		for (i=0;i<lola.size();++i)
		{
			cout << lola[i].first << " ";
			foo = lola[i].second;
			for (j=0;j<foo.size();++j)
			{
				cout << " " << foo[j];
			}
			cout << "\n";
		}
*/
	
	vector<std::pair<std::string, vector<int> > >().swap(lola); //clear lola
}

//calculates allele frequencies for all alleles at all loci, updates vector of struct Alfreq, which contains the relational data
void MyCalculateAlleleFrequencies(vector<std::pair<std::string, vector<int> > > RefAllelesByLocus, vector<Alfreq>& AlleleFrequencies)
{
	unsigned int i, j, z;
	double freq;
	std::string b;
	vector<int> AllAlleles;
	vector<int> UniqAlleles;
	set<int> AlleleSet;

	Alfreq laf; //locusname, allelenames, frequencies
	static const struct Alfreq emptylaf; //this will be used to zero struct between loops
	
	for (i=0;i<RefAllelesByLocus.size();++i)
	{
		//empty containers
		laf = emptylaf;
		vector<int>().swap(UniqAlleles); //clear UniqAlleles
		AlleleSet.clear(); //clear AlleleSet
		
		//get locus name, add to struct
		b = RefAllelesByLocus[i].first;
		laf.locusname = b;
		
		//compress list of all alleles at this locus into unique alleles
		AllAlleles = RefAllelesByLocus[i].second; //get the vector of all alleles at locus i
		for (j=0;j<AllAlleles.size();++j) 
		{
			AlleleSet.insert( AllAlleles[j] ); //filter out redundant alleles by dumping the vector into a set
		}
		UniqAlleles.assign(AlleleSet.begin(), AlleleSet.end()); //assign the unique alleles to a vector
		
		//for each allele in UniqAlleles count the number of occurrences in AllAlleles, calc frequency, add allele name and freq to struct
		for (j=0;j<UniqAlleles.size();++j)
		{
			int al = UniqAlleles[j];
			laf.allelenames.push_back(al); //add allele name to struct
			z = count(AllAlleles.begin(), AllAlleles.end(), al);
			freq = double(z)/double(AllAlleles.size());
			laf.frequencies.push_back(freq); //add allele frequency to struct
		}
		
		AlleleFrequencies.push_back(laf);
	}
}

//determine the size of a file on disk
std::ifstream::pos_type filesize(const char* filename)
{
	std::ifstream in(filename, std::ifstream::ate | std::ifstream::binary);
	return in.tellg(); 
}



/***************MAIN*****************/

int main( int argc, char* argv[] )
{
	//***MPI: INITIAL STEPS***
	MPI_Init(&argc, &argv);  //Initialize MPI.
	int procid; MPI_Comm_rank(MPI_COMM_WORLD, &procid);  //Get the individual process ID.
	int nprocs; MPI_Comm_size(MPI_COMM_WORLD, &nprocs);

	//***MPI: ALL PROCESSORS PARSE THE COMMAND LINE***
	if (argc < 3) Quit(procid, "Usage: m+ varfile datfile [-m mincoresize maxcoresize samplingfreq reps outputfile] [-r] [-k kernelfile] [-a idealcorefile] [-s seed]");
	unsigned long long seed = (unsigned long long)chrono::high_resolution_clock::now().time_since_epoch().count();
	//get mandatory command line arguments
	char* VarFilePath = argv[1];
	char* DatFilePath = argv[2];
	
	//initialize optional command line arguments
	unsigned int MinCoreSize;
	unsigned int MaxCoreSize;
	int SamplingFreq;
	int NumReplicates;
	char* OutFilePath;
	char* KerFilePath;
	char* IdealFilePath;

	//declare variables
	unsigned int i, j;
	string DoM = "no"; //switch to perform M+ optimization
	string Rarify = "no"; //switch to use rarefaction to correct allele count for sample size differences
	string Kernel = "no"; //switch to include a mandatory set in the core
	string Ideal = "no"; //switch to compute the ideal core, using A* algorithm
	vector<std::string> KernelAccessionList;
	vector<std::string> BadFiles;
	string bf;

	//parse the command line for options
	for (int i=0;i<argc;i++)
	{
		if ( string(argv[i]) == "-m" ) 
    	{
        	if (i + 5 >= argc) Quit(procid, "-m needs five values.");
        	DoM = "yes";
        	MinCoreSize = atoi(argv[i+1]);
			MaxCoreSize = atoi(argv[i+2]);
			SamplingFreq = atoi(argv[i+3]);
			NumReplicates = atoi(argv[i+4]);
			OutFilePath = argv[i+5];
		}

		if ( string(argv[i]) == "-s" && i + 1 < argc ) seed = strtoull(argv[i+1], NULL, 10);

		if ( string(argv[i]) == "-r" ) 
    	{
        	Rarify = "yes";
		}

		if ( string(argv[i]) == "-k" && i + 1 < argc ) 
    	{
        	Kernel = "yes";
        	KerFilePath = argv[i+1];
        	KernelAccessionList = MySetKernel(KerFilePath);
			//verify that specified input file actually exists
			if (fileExists(KerFilePath) == 0) 
			{
				bf = "KerFilePath = ";
				bf += KerFilePath;
				BadFiles.push_back(bf);
			}
		}
		
		if ( string(argv[i]) == "-a" && i + 1 < argc ) 
    	{
        	Ideal = "yes";
        	IdealFilePath = argv[i+1];
		}
	}
	
	//test whether all files specified on the command line exist
	if (fileExists(VarFilePath) == 0) 
	{
		bf = "VarFilePath = ";
		bf += VarFilePath;
		BadFiles.push_back(bf);
	}
	if (fileExists(DatFilePath) == 0) 
	{
		bf = "DatFilePath = ";
		bf += DatFilePath;
		BadFiles.push_back(bf);
	}
	
	if (BadFiles.size() > 0)
	{
		//***MPI: MASTER 0 SHARES THE BAD NEWS***
		if ( procid == 0)
		{
			cout << "\nThe following variables appear to contain misspecified paths:\n";
			for (i=0;i<BadFiles.size();++i)
			{
				cout << "  " << BadFiles[i] << "\n";
			}
			cout << "\nPlease check the command line.  Quitting...\n\n";
		}
		
		//***MPI: ALL PROCESSORS QUIT***
		exit (EXIT_FAILURE);
	}
	
	//***MPI: MASTER 0 PRINTS RUN SPECS***
	//print out input variables
	if ( procid == 0 )
	{
		cout << "Input variables:\n  VarFilePath = " << VarFilePath << "\n";
		cout << "  DatFilePath = " << DatFilePath << "\n";
		if (DoM == "yes")
		{
			cout << "  -m invoked:\n";
			cout << "    MinCoreSize = " << MinCoreSize << "\n";
			cout << "    MaxCoreSize = " << MaxCoreSize << "\n";
			cout << "    SamplingFreq = " << SamplingFreq << "\n";
			cout << "    NumReplicates = " << NumReplicates << "\n";
			cout << "    OutFilePath = " << OutFilePath << "\n";
		}
		if (Rarify == "yes")
		{
			cout << "  -r invoked:\n";
			cout << "    Using rarefaction for M+ search\n";
		}
		if (Kernel == "yes") 
		{
			cout << "  -k invoked:\n";
			cout << "    KerFilePath = " << KerFilePath << "\n";
		}
		if (Ideal == "yes")
		{
			cout << "  -a invoked:\n";
			cout << "    IdealFilePath = " << IdealFilePath << "\n";
		}
	}
	
	//catch some errors in the command line, all procs do this so that if one fails, they can all be made
	//to quit easily.  This instead of doing the test on procid==0 and sending a kill to all other procs.
	if (DoM == "yes")
	{
		if (nprocs < 2) Quit(procid, "-m needs at least 2 processes (one collects results, the others search).");
		if (SamplingFreq < 1 || NumReplicates < 1 || MinCoreSize < 1) Quit(procid, "The core size, sampling frequency and number of replicates must be at least 1.");
		int writable = 1;
		if (procid == 0) { ofstream o(OutFilePath, ios::out | ios::app); writable = o.good(); }
		MPI_Bcast(&writable, 1, MPI_INT, 0, MPI_COMM_WORLD);
		if (!writable) Quit(procid, string("Cannot write the output file ") + OutFilePath + ".");
		if (MinCoreSize > MaxCoreSize) 
		{
			if ( procid == 0 ) cout << "ERROR:  The minimum core size ("<<MinCoreSize<<") is greater than the maximum core size.  Please correct the command line arguments.  Quitting...\n\n";
    		exit (EXIT_FAILURE); //master0 reports above, everybody quits here
    	}
		if (MinCoreSize == 1)
		{
			if ( procid == 0 ) cout << "ERROR:  A minimum core size of 1 is not allowed.  Please correct the command line.  Quitting...\n\n"; 
			exit (EXIT_FAILURE); //master0 reports above, everybody quits here
		}
		if (KernelAccessionList.size() > MinCoreSize)
		{
			if ( procid == 0 ) cout << "ERROR:  The number of mandatory accessions ("<<KernelAccessionList.size()
				 <<") is greater than the minimum core size ("<<MinCoreSize
				 <<").  Please modify the kernel file or the command line argument.  Quitting...\n\n";
				exit (EXIT_FAILURE);
		}
	}
	if (Kernel == "yes" && Ideal == "yes" && DoM == "no")
	{
		if ( procid == 0 ) cout << "ERROR:  A* search cannot be performed with a kernel file.  Please correct the command line.  Quitting...\n\n";
		exit (EXIT_FAILURE);
	}

	//DETERMINE MACHINE CONFIGURATIION
	int ncpu = sysconf( _SC_NPROCESSORS_ONLN );

	//PROCESS INPUT DATA.  The master reads the files, the other processes get only what the search needs (one bit per allele and accession).
	
	//start the clock
	time_t starti,endi;
	time (&starti);
	double dif = 0;
	std::string Error;

	//.var file
	vector<int> AllColumnIDList;
	vector<std::string> AllLociNameList;
	vector<int> ActiveColumnIDList;
	vector<std::string> ActiveLociNameList;
	vector<int> TargetColumnIDList;
	vector<std::string> TargetLociNameList;
	vector<vector<int> > ColKeyToAllAlleleByPopList;
	vector<int> ReferenceOrTargetKey;
	vector<int> PloidyList;
	vector<std::string> UniqLociNamesList;

	if (procid == 0)
	{
		char * d = MyBigRead(VarFilePath);
		MyProcessVarFile(d, AllColumnIDList, AllLociNameList, ActiveColumnIDList, ActiveLociNameList, TargetColumnIDList, TargetLociNameList, ColKeyToAllAlleleByPopList, ReferenceOrTargetKey, PloidyList, UniqLociNamesList, Error); 
		//all but first variable above are updated as references in MyProcessVarFile
		free(d);
	}
	Check(procid, Error);

	//***MPI: MASTER 0 PRINTS OUT LOCUS SPECS***
	if ( procid == 0 ) 
	{
		//Print out ActiveColumnIDList and ActiveLociNameList
		if (ActiveColumnIDList.size() == 0)
		{
			cout << "\nThere are no active loci.\n";
		}
		else
		{
			cout << "\nActive Locus	Column\n";
			std::string all;
			for (i=0; i < ActiveColumnIDList.size(); i++) all += ActiveLociNameList[i] + "\t" + std::to_string(ActiveColumnIDList[i] + 1) + "\n";
			cout << all;
		}

		//Print out TargetColumnIDList and TargetLociNameList
		if (TargetColumnIDList.size() == 0)
		{
			cout << "\nThere are no target loci.\n";
		}
		else
		{
			cout << "\nTarget Locus	Column\n";
			std::string all;
			for (i=0; i < TargetColumnIDList.size(); i++) all += TargetLociNameList[i] + "\t" + std::to_string(TargetColumnIDList[i] + 1) + "\n";
			cout << all;
		}

		//process .dat file
		cout << "\nProcessing .dat file...\n";
	}


	//***MPI: MASTER 0 READS THE DAT FILE***
	vector<std::string> FullAccessionNameList;
	vector<int> PopSizes; //synchronized with FullAccessionNameList
	vector<int> AllAlleles;
	unsigned int NumRows = 0;
	vector<vector<vector<int> > > ActiveAlleleByPopList; //structure of this 3D vector is:
	vector<vector<vector<int> > > TargetAlleleByPopList; // { { {pop1,loc1 alleles},{pop1,loc2 alleles},...}, { {pop2,loc1 alleles},{pop2,loc2 alleles},...} }
	if (procid == 0)
	{
		char * d = MyBigRead(DatFilePath);
		vector<vector<vector<int> > > AllAlleleByPopList;
		MyProcessDatFile(d, AllColumnIDList, ColKeyToAllAlleleByPopList, AllAlleleByPopList, FullAccessionNameList, PopSizes, AllAlleles, NumRows, Ideal == "yes", Rarify, Error);
		free(d);
		if (Error.empty()) MyReduceToRef(AllAlleleByPopList, ReferenceOrTargetKey, ActiveAlleleByPopList, TargetAlleleByPopList); //latter 2 variables updated as reference
	}
	Check(procid, Error);

	//CALCULATE SOME USEFUL VARIABLES
	//get total number of accessions
	unsigned int NumberOfAccessions = ActiveAlleleByPopList.size();
	MPI_Bcast(&NumberOfAccessions, 1, MPI_UNSIGNED, 0, MPI_COMM_WORLD);
	
	//catch a possible error in the command line
	if (DoM == "yes")
	{
		if (MaxCoreSize > NumberOfAccessions)
		{
			if ( procid == 0 ) cout << "ERROR:  Maximum core size of "<<MaxCoreSize<< " is greater than the number of accessions.  Please set to a lower value. Quitting...\n\n";
			exit (EXIT_FAILURE); //master0 reports above, everybody quits here
		}
	}

	vector<Alfreq> AlleleFrequencies; //used only by A*, which runs on the master
	if (Ideal == "yes" && procid == 0)
	{
	//1. remove target alleles from AllAlleles
	vector<int> AllRefAlleles = MyRemoveTargetAlleles(AllAlleles, AllColumnIDList, TargetColumnIDList);
	vector<int>().swap(AllAlleles); //clear variable, no longer needed
	
	//2. put AllRefAlleles into a 2d vector, samples are rows
	vector<vector<int> > RefAllelesIntoRows(NumRows, vector<int> ( ActiveLociNameList.size() ));
	MyMakeRefAllelesIntoRows(AllRefAlleles, ActiveLociNameList, RefAllelesIntoRows);
	vector<int>().swap(AllRefAlleles); //clear variable, no longer needed

	//3. extract alleles into vector of pairs (ignores missing data -9999)
	vector<std::pair<std::string, vector<int> > > RefAllelesByLocus; // first = locus name, second = vector of all alleles present, updated as reference below
	MyMakeRefAllelesByLocus(RefAllelesIntoRows, ActiveLociNameList, RefAllelesByLocus);
	vector<vector<int> >().swap(RefAllelesIntoRows); //clear variable, no longer needed
	
	//4. calculate allele frequencies, finally (ignores missing data -9999)
	MyCalculateAlleleFrequencies(RefAllelesByLocus, AlleleFrequencies);
	vector<std::pair<std::string, vector<int> > >().swap(RefAllelesByLocus); //clear variable, no longer needed
	}
	vector<int>().swap(AllAlleles);
	
	/*	
		//print out structs containing allele frequencies
		Alfreq laf;
		vector<int> anames;
		vector<double> frqs;
		for (i=0;i<AlleleFrequencies.size();++i)
		{
			cout << AlleleFrequencies[i].locusname << "\n";
		
			laf = AlleleFrequencies[i];
			anames = AlleleFrequencies[i].allelenames;
			frqs = AlleleFrequencies[i].frequencies;
			for (j=0;j<anames.size();++j)
			{
				cout << " " << anames[j];
				cout << " " << frqs[j] << "\n";
			}
		}
	*/
	
	//from list of all accession names, generate an index that is used later to locate alleles belonging to specific accessions
	vector<int> AccessionNameList;
	for (i=0;i<NumberOfAccessions;i++) AccessionNameList.push_back (i);
	//make a similar list for only those accessions contained in the kernel
	vector<int> KernelAccessionIndex;
	if (procid == 0 && Kernel == "yes") 
	{
		for (i=0;i<KernelAccessionList.size() && Error.empty();i++)
		{
			//find the name in the KernelAccessionList in the FullAccessionNameList
			j = std::find(FullAccessionNameList.begin(), FullAccessionNameList.end(), KernelAccessionList[i]) - FullAccessionNameList.begin();
			if (j<FullAccessionNameList.size()) KernelAccessionIndex.push_back(AccessionNameList[j]);
			else Error = "Kernel accession \"" + KernelAccessionList[i] + "\" is not in the dat file.";
		}
	}
	Check(procid, Error);
	int nk = KernelAccessionIndex.size();
	MPI_Bcast(&nk, 1, MPI_INT, 0, MPI_COMM_WORLD);
	KernelAccessionIndex.resize(nk);
	if (nk>0) MPI_Bcast(&KernelAccessionIndex[0], nk, MPI_INT, 0, MPI_COMM_WORLD);
	//reverse sort KernelAccessionIndex, necessary later
	std::sort(KernelAccessionIndex.begin(), KernelAccessionIndex.end(), std::greater<int>());

	//seed the random number generator for each procid
	MPI_Bcast(&seed, 1, MPI_UNSIGNED_LONG_LONG, 0, MPI_COMM_WORLD);
	if (procid == 0) cout << "  Random seed = " << seed << " (repeat with -s, same number of processes)\n";
	std::mt19937_64 rng(seed*(procid+1));    // random-number engine used (Mersenne-Twister in this case), seeded with time*procid

	//get maximum number of alleles possible at each locus for active and target
	vector<int> ActiveMaxAllelesList, TargetMaxAllelesList;
	AlleleBits ActiveBits, TargetBits;
	if (procid == 0)
	{
		//If Rarify="yes", reduce the Active(Target)AlleleByPopList to the smallest non-zero sample size for each locus
		if (Rarify == "yes")
		{
			cout << "    Rarefaction...\n";
			vector<unsigned int> sss = Mysss(ActiveAlleleByPopList); //smallest non-zero sample size for each Active locus
			vector<unsigned int> sst = Mysss(TargetAlleleByPopList); //the same for each Target locus
			MyRarifyData(ActiveAlleleByPopList, sss, rng);
			MyRarifyData(TargetAlleleByPopList, sst, rng);
			if (std::find(sss.begin(), sss.end(), 0u) != sss.end()) Error = "Some sample sizes = 0 after rarefaction.  Remove loci with missing data for all members of an accession.";
		}
		ActiveMaxAllelesList = MyGetMaxs(ActiveAlleleByPopList);
		TargetMaxAllelesList = MyGetMaxs(TargetAlleleByPopList);
		if (Error.empty() && std::find(ActiveMaxAllelesList.begin(), ActiveMaxAllelesList.end(), 0) != ActiveMaxAllelesList.end()) Error = "A reference locus has no data in any accession.  Remove it from the var file (or give it type 0).";
		if (Error.empty() && std::find(TargetMaxAllelesList.begin(), TargetMaxAllelesList.end(), 0) != TargetMaxAllelesList.end()) Error = "A target locus has no data in any accession.  Remove it from the var file (or give it type 0).";
	}
	Check(procid, Error);
	if (DoM == "yes")
	{
		if (procid == 0)
		{
			MakeBits(ActiveAlleleByPopList, ActiveMaxAllelesList, ActiveBits);
			MakeBits(TargetAlleleByPopList, TargetMaxAllelesList, TargetBits);
		}
		BcastBits(ActiveBits);
		BcastBits(TargetBits);
	}

	//stop the clock
	if (procid == 0) 
	{
		time (&endi);
		dif = difftime (endi,starti);
	}

	//***MPI: MASTER 0 PRINTS DAT FILE SPECS
	if ( procid == 0 ) 
	{
		if (dif == 1)
			cout << "Input files processed.  Elapsed time = "<< dif << " second.\n\n";
		else
			cout << "Input files processed.  Elapsed time = "<< dif << " seconds.\n\n";
		
		cout << "Number of accessions = " << NumberOfAccessions << ", Number of reference loci = " << ActiveAlleleByPopList[0].size() 
			<< "\n  Number of target loci = "<< TargetAlleleByPopList[0].size();
		if (Kernel == "yes") cout << ", Number of kernel accessions = " << KernelAccessionList.size() << "\n\n";
		else cout << "\n\n";
	}
	
	//PERFORM A* USING MASTER 0 ONLY (A* uses OpenMP)
	if ( procid == 0 )
	{
		if (Ideal == "yes")
		{
			int parallelism_enabled = 1; //0=no, not 0 = yes
			if (parallelism_enabled == 0) cout << "\nBeginning serial A* search...\n\n";
			else cout << "\nBeginning parallel A* search (" << ncpu << " threads)...\n\n";
				
			//start the clock
			time_t start1,end1;
			time (&start1);

			//run A*
			aStar
			(
				IdealFilePath, 
				ActiveAlleleByPopList, 
				ActiveMaxAllelesList, 
				UniqLociNamesList, 
				ReferenceOrTargetKey, 
				FullAccessionNameList, 
				PloidyList, 
				PopSizes, 
				AlleleFrequencies, 
				parallelism_enabled,
				start1
			);
		
			//stop the clock
			time (&end1);
			double dif = difftime (end1,start1);
			cout << "\nA* search complete.  Elapsed time = "<< dif << " seconds.\n\n";
		}	
	}
	
	//PERFORM M+
	if (DoM == "yes")
	{
		if ( procid == 0 ) cout << "\nBeginning parallel M+ search (" << nprocs << " processors)...\n\n";
		
		//start the clock
		time_t startm,endm;
		time (&startm);
		
		//run M+
		mp
		(
		MinCoreSize,
		MaxCoreSize,
		SamplingFreq,
		NumReplicates,
		OutFilePath,
		rng,
		Kernel,
		KernelAccessionIndex,
		AccessionNameList,
		ActiveBits,
		TargetBits,
		FullAccessionNameList
		);
		
		//stop the clock
		time (&endm);
		double dif = difftime (endm,startm);
		if ( procid == 0 ) cout << "\nM+ search complete.  Elapsed time = "<< dif << " seconds.\n\n";
	
	}
		
	//Terminate MPI.
	MPI_Finalize();

	return 0;
}
