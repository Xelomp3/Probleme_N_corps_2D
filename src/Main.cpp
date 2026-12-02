#include "../include/Parameter.h"

#include <string>
#include <iostream>


using namespace std;



int main( int argc, char ** argv )
{
	// Arguments du programme
	if (argc!=2) 
	{
		cerr << "usage: " << argv[0] << " <input.toml>" << endl;
		exit(-1);
	}
	const string filename = argv[1];


	// Lecture des paramètres
	Parameters params;
	params.read_from_file( filename );
    params.print(); 

	return 0;
}