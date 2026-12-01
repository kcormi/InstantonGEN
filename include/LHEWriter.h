#include <fstream>
#include <vector>
#include <string>

#include "particles.h"
#include "TLorentzVector.h"

using namespace std;

class LHEWriter
{
    private:
        ofstream oF;
        ofstream otherF;

    public:
        LHEWriter(string fName, double sqrtS, bool isweight);
        ~LHEWriter();

        int writeEvent(vector<particle> outParts, double Q, double weight = 1, int idStartSecondCollision = 0, int header_nparts = 0, std::string header = "", std::string comment = "" );
        int close();

};
