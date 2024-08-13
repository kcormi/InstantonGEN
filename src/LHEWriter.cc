#include "../include/LHEWriter.h"
#include <iostream>
#include <math.h>
using namespace std;

LHEWriter::LHEWriter(string fName, double sqrtS, bool isweight)
{
    string weightOption = isweight?"4":"3";
    oF.open((fName+".lhe").c_str());
    oF << std::scientific;
    oF << "<LesHouchesEvents version=\"1.0\">" << endl;
    oF << "<header>" << endl;
    oF << "</header>" << endl;
    oF << "<init>" << endl;
    oF << "\t2212 2212 " << sqrtS/2.0 << " " << sqrtS/2.0 << " 292200 292200 292200 292200 "<<weightOption<<" 1" << endl;//beam conditions information
    oF << "\t7.3 1.0 1.0 7000" << endl;//sphaleron process information
    oF << "</init>" << endl;
}

LHEWriter::~LHEWriter()
{
}

int LHEWriter::writeEvent(vector<particle> outParts, double Q, double weight, int idStartSecondCollision)
{
    //cout << "size check: " << decayK.size() << "\t" << decayPIDs.size() << "\t" << decayColz.size() << endl;
    oF << "<event>" << endl;
    oF << "\t" << outParts.size() << " 7000 "<<weight<<" "<< Q << " 7.3e-03 0.118" << endl;
    std::vector<double> incomingE;
    std::vector<double> incomingPx;
    std::vector<double> incomingPy;
    std::vector<double> incomingPz;
    std::vector<double> outgoingE;
    std::vector<double> outgoingPx;
    std::vector<double> outgoingPy;
    std::vector<double> outgoingPz;

    double iE  = 0;
    double iPx = 0;
    double iPy = 0;
    double iPz = 0;
    double oE  = 0;
    double oPx = 0;
    double oPy = 0;
    double oPz = 0;


    int last_incoming = 0;
    for(int i = 0; i < int(outParts.size()); i++)
    {
        oF << "\t" << outParts[i].pid;

        if((i < 2) || (i == idStartSecondCollision) || (i == (idStartSecondCollision + 1)) ) {
            oF << "\t-1\t";
            if ( i > last_incoming+1) {
                incomingE.push_back(iE);
                incomingPx.push_back(iPx);
                incomingPy.push_back(iPy);
                incomingPz.push_back(iPz);
                outgoingE.push_back(oE);
                outgoingPx.push_back(oPx);
                outgoingPy.push_back(oPy);
                outgoingPz.push_back(oPz);

                iE  = 0;
                iPx = 0;
                iPy = 0;
                iPz = 0;
                oE  = 0;
                oPx = 0;
                oPy = 0;
                oPz = 0;
            }
            last_incoming = i;
            iE += outParts[i].p4v.E();
            iPx += outParts[i].p4v.Px();
            iPy += outParts[i].p4v.Py();
            iPz += outParts[i].p4v.Pz();
        }
        else {
             oF << "\t1\t";
            oE += outParts[i].p4v.E();
            oPx += outParts[i].p4v.Px();
            oPy += outParts[i].p4v.Py();
            oPz += outParts[i].p4v.Pz();
        }
        oF << outParts[i].m1 << "\t" << outParts[i].m2 << "\t";

        oF << outParts[i].color[0] <<"\t"<<outParts[i].color[1]<<"\t";

        oF << outParts[i].p4v.Px() << "\t";
        oF << outParts[i].p4v.Py() << "\t";
        oF << outParts[i].p4v.Pz() << "\t";
        oF << outParts[i].p4v.E() << "\t";
        oF << outParts[i].p4v.M() << "\t";
        oF << "0\t9" << endl;
    }
    incomingE.push_back(iE);
    incomingPx.push_back(iPx);
    incomingPy.push_back(iPy);
    incomingPz.push_back(iPz);
    outgoingE.push_back(oE);
    outgoingPx.push_back(oPx);
    outgoingPy.push_back(oPy);
    outgoingPz.push_back(oPz);
    oF << "</event>" << endl;
    //cout << "size check: " << decayK.size() << "\t" << decayPIDs.size() << "\t" << decayColz.size() << endl;
    bool writeEvent = false;
    if (writeEvent) {
        std::cout << "<event>" << endl;
        std::cout << "\t" << outParts.size() << " 7000 "<<weight<<" "<< Q << " 7.3e-03 0.118" << endl;
        for(int i = 0; i < int(outParts.size()); i++)
        {
            std::cout << "\t" << outParts[i].pid;

            if((i < 2) || (i == idStartSecondCollision) || (i == (idStartSecondCollision + 1)) ) std::cout << "\t-1\t";
            else std::cout << "\t1\t";
            std::cout << outParts[i].m1 << "\t" << outParts[i].m2 << "\t";

            std::cout << outParts[i].color[0] <<"\t"<<outParts[i].color[1]<<"\t";

            std::cout << outParts[i].p4v.Px() << "\t";
            std::cout << outParts[i].p4v.Py() << "\t";
            std::cout << outParts[i].p4v.Pz() << "\t";
            std::cout << outParts[i].p4v.E() << "\t";
            std::cout << outParts[i].p4v.M() << "\t";
            std::cout << "0\t9" << endl;
        }
        std::cout << "</event>" << endl;
        for ( int i =0; i < incomingE.size(); ++i ){
            std::cout << "E " << incomingE[i] << " " <<outgoingE[i] << std::endl;
            std::cout << "Px " << incomingPx[i] << " " <<outgoingPx[i] << std::endl;
            std::cout << "Py" << incomingPy[i] << " " <<outgoingPy[i] << std::endl;
            std::cout << "Pz " << incomingPz[i] << " " <<outgoingPz[i] << std::endl;
            std::cout << "M " << sqrt(pow(incomingE[i],2) - (pow(incomingPx[i],2) + pow(incomingPy[i],2) + pow(incomingPz[i],2))) << " "  << sqrt( pow(outgoingE[i],2) - (pow(outgoingPx[i],2) + pow(outgoingPy[i],2) + pow(outgoingPz[i],2))) << std::endl; 
        }
    }
    return 1;
}

int LHEWriter::close()
{
    oF << "</LesHouchesEvents>" << endl;
    oF.close();
    return 1;
}
