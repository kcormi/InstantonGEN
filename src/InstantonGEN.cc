#include <iostream>
#include <stdlib.h> 
#include <cmath>
#include <vector>
#include <string>

#include "LHAPDF/LHAPDF.h"

#include "TLorentzVector.h"
#include "TGenPhaseSpace.h"
#include "TRandom3.h"
#include "TTree.h"
#include "TFile.h"
#include "TF1.h"
#include "TH1.h"
#include "TH2.h"
#include "TMath.h"
#include "TString.h"

#include "../include/configBuilder.h"
#include "../include/InstantonGEN.h"
#include "../include/LHEWriter.h"
#include "../include/rambo.h"
#include "../include/linearInterpolation.h"
#define ARGS 8
#define MPW 5.0e-2

using namespace LHAPDF;
using namespace std;
using namespace constants;

int main(int argc, char* argv[])
{

    //read arguements and do conversions and checks on them
    if(argc != ARGS+1 && argc != ARGS+2 && argc != ARGS+3 && argc != ARGS+4 && argc != ARGS+5)
    {
        cout << "InstantonGEN sqrtS Nevents randomSeed randomSeed2  minMass maxweight Nf Filename [isWeighted (default 0)] [radiationScale (default 1.0)] [NINST (default 1)] [veto multiplier (default 1)]" << endl;
        return -99;
    }

    float SQRTS = atof(argv[1]);
    float thr = atof(argv[5]);
    int thr_pow = 6;
    bool doRegulated = false;
    if (doRegulated) {
        std::cout << "Regulating instanton transition energy cross section with energy [GeV] and power " << thr << ", " << thr_pow << std::endl;
    } else {
        std::cout << "Running hard cutoff of instanton lower threshold at [GeV] " << thr << std::endl ;
    }
    bool falseScale = false;
    double scale_val = 4.0;
    if (falseScale){
        std::cout << "Using a fake scale of thr divided by " << scale_val << std::endl;
    }
    float MCW = atof(argv[6]);
    if(MCW < 0.0)
    {
        cout << "maxweight must be greater than zero" << endl;
        return -99;
    }
    int Nevt = atoi(argv[2]);
    int Nf = atoi(argv[7]);
    if ( (Nf > 6 || Nf < 1) && (Nf != -1)){
        cout << "Nf must be between 1 and 6, or -1" << endl;
        return -99;
    }
    std::cout << "Using Nf = " << Nf << std::endl;

    std::string external_scale_file = "scale_values.csv"; // taken as a distribution of scales from non-diffractive collisions
    std::string external_lhe_file = "lhe_info.lhe"; // take to write in the first emission, should match above scale file
    bool fake_external_scales = false;
    bool use_fixed_scale = true;
    double fixed_scale = 6500;
    if (use_fixed_scale) {
            std::cout << "Setting all events to used the fixed scale " << fixed_scale << std::endl; 
    }

    bool veto_small_impact_parameter = false;
    if(veto_small_impact_parameter){
        std::cout << "Vetoing some fraction of events based on benhancement_factor/max(benhancement_factor) " << std::endl;
    }

    bool generate_first_mpi = false;
    double average_veto_rate = 4.8663;
    double veto_rate;
    double inv_veto_rate;
    double veto_multiplier = 1;
    if(argc == ARGS+5) veto_multiplier = atof(argv[12]);
    cout << "Veto multiplier  " <<  veto_multiplier << endl;

    bool do_flat_veto = false;
    int nveto = 0;
    if (generate_first_mpi) {
        std::cout << "Taking first emission from external lhe file " << external_lhe_file << "and using external scales from " << external_scale_file << std::endl;
        if (average_veto_rate >= 0 )  {
            if (do_flat_veto) {
                std::cout << "Doing flat MPI veto with probability 1/" << average_veto_rate << std::endl;
            } else {
                std::cout << "Vetoing first mpi with probability of (NINST*" << veto_multiplier << ")/(nmpi_avg*benhancement) with nmpi_avg = " << average_veto_rate << std::endl;
            }
        } else {
            std::cout << "Never Vetoing first mpi, veto rate is" << average_veto_rate << std::endl;
        }
        fake_external_scales = true;
    }
    if (fake_external_scales) {
        std::cout << " Using fake external scales from " << external_scale_file << std::endl;
    }

    string ofName = string(argv[8]);
    bool isweight = false;
    if(argc >= ARGS+2) isweight = atoi(argv[9]);

    float radiationScale = 1;
    if(argc >= ARGS+3) radiationScale = atof(argv[10]);
    cout << "scaling q-scale for n-gluons by  " << radiationScale << endl;

    int NINST;
    float MEAN=1;
    if(argc >= ARGS+4 ) MEAN = atof(argv[11]);
    cout << "Number of instantons generated per event  " << MEAN << endl;

    bool do_poisson = false;
    std::vector<double> poisson_cdf;
    if (do_poisson){
        std::cout << "Treating MEAN as the poisson mean: " << MEAN << std::endl;
        int MAXN = 10;
        float running_sum = 0;
        int factorial = 1;
        float expo = std::pow(2.71828, -MEAN);
        for( int i = 0; i < MAXN; i++) {
            factorial *= std::max(1, i );
            float this_pow = std::pow( MEAN, i );
            running_sum += this_pow/factorial;
            float this_cdf = running_sum * expo;
            std::cout << "Poisson CDF with lamda = "  << MEAN << ", k = " << i << " is " << this_cdf << std::endl;
            poisson_cdf.push_back(this_cdf);
        }
    } else {
        std::cout << "Generating exactly " << MEAN << " instantons per event. " << std::endl;
        NINST = MEAN;
    }
    //Init structures needed during generatation
    double maxwt = 0;
    double maxMCtot = 0.0;

    int NF = 0;
    TRandom3 rand;
    int rndmSeed = atoi(argv[3]);
    rand.SetSeed(rndmSeed);
    particleBase *partBase = new particleBase();
    configBuilder confBuild;
    vector<double> daughtersPt;
    vector<double> daughtersEta;
    vector<double> daughtersPhi;
    vector<double> daughtersE;
    vector<double> daughtersE_com;
    vector<double> daughtersID;
    TLorentzVector mom(0.0,0.0,0.0,0.0);
    TLorentzVector u1(0.0,0.0,0.0,0.0);
    TLorentzVector u2(0.0,0.0,0.0,0.0);

    double weight = 1.0;

    //TGenPhaseSpace gen;
    double x1 = 0.0;
    double x2 = 0.0;
    int iq1 = 0;
    int iq2 = 0;
    double Q2 = 0.0;
    double Q2MAX = 0.0;
    double momM = 0.0;
    double pz = 0.0;
    double rapidity = 0.0;
    double st = 0.0;
    int nd = 0;
    int NI_THIS = 0;
    //Init output files
    TFile *myF = new TFile((ofName+".root").c_str(),"RECREATE","Holds daughters from instanton decay");
    LHEWriter lheF(ofName, SQRTS, isweight);

    //Prepare for the importance sampling according to the parton-level XS.
    //Get the integral of parton level XS from the list of differential XS.
    double XSIntegral[LEN];
    getIntegral(&XSIntegral[0], ENERGYPARTON, XS, LEN);
    //Get the cumulative distribution function and the probability distribution (proportional to parton level XS) of instanton mass
    double CDF[LEN];
    getCDF(&CDF[0], ENERGYPARTON, XS, LEN);
    double XSPDF[LEN];
    getPDF(&XSPDF[0], ENERGYPARTON, XS, LEN);
    //Get the value of CDF at the lower boundary of mass and the integrated XS above this threshold.
    double lower_bound;
    if (doRegulated) {
        lower_bound = Nf <= 3 ? ENERGYPARTON[0] : 5.;
        lower_bound = Nf <= 4 ? lower_bound : 15.;
        std::cout << "Absolute kinematic lower bound is [GeV] " << lower_bound << std::endl;
    } else {
        lower_bound =thr;
    }
    double CDFThr = getInterpoCDF(lower_bound, ENERGYPARTON, CDF, XSPDF, LEN);
    double XSIntegralThr = XSIntegral[LEN-1] * (1 - CDFThr);


    string massList = "Instanton mass list: ";
    for(int i = 0; i < LEN; i++) massList += std::to_string(ENERGYPARTON[i])+"\t";

    string XSList = "Instanton XS list: ";
    for(int i = 0; i < LEN; i++) XSList += std::to_string(XS[i])+"\t";

    string CDFList = "Instanton CDF list: ";
    for(int i = 0; i < LEN; i++) CDFList += std::to_string(CDF[i])+"\t";

    string PDFList = "Instanton PDF list: ";
    for(int i = 0; i < LEN; i++) PDFList += std::to_string(XSPDF[i])+"\t";

    cout<<massList<<endl;
    cout<<XSList<<endl;
    cout<<CDFList<<endl;
    cout<<PDFList<<endl;

    cout<<"CDFThr: "<<CDFThr<<endl;
    //Init parton distribution functions
    const PDF* LHApdf = mkPDF("CT10",0);
    //cout << LHApdf->xfxQ2(2, 0.5, SQRTS*SQRTS) << endl;
    //
    std::ifstream pythia_scales(external_scale_file);
    double py_scale_mass;
    double py_scale_pt;
    int py_nmpi;
    double py_benhancement;
    std::vector<double> mass_vals;
    std::vector<double> pt_vals;
    std::vector<int> mpi_vals;
    std::vector<double> benhancement_vals;
    double max_benhancement = -1;
    if (fake_external_scales){
        while ( pythia_scales >> py_scale_mass >> py_scale_pt >> py_nmpi >> py_benhancement){
            mass_vals.push_back( py_scale_mass );
            pt_vals.push_back( py_scale_pt );
            mpi_vals.push_back( py_nmpi );
            benhancement_vals.push_back(py_benhancement); 
            max_benhancement = std::max( max_benhancement, py_benhancement);
        }
    }

    std::ifstream pythia_emissions(external_lhe_file);
    std::string lhe_to_keep;
    std::string lhe_line;
    std::vector<std::string> lhe_events;
    std::vector<std::string> lhe_headers;
    std::vector<int> lhe_nparts;
    std::vector<int> lhe_max_colours;
    int max_colour = 0;
    bool start_events = false;
    int event_line_counter = 0;
    if (generate_first_mpi) {
        while ( std::getline(pythia_emissions,lhe_line) ){
            if (start_events){
                if (lhe_line == "</event>"){
                    lhe_events.push_back(lhe_to_keep);
                    lhe_nparts.push_back(event_line_counter - 1);
                    lhe_max_colours.push_back(max_colour);
                    lhe_to_keep = "";
                } else if (lhe_line == "<event>" ) {
                    event_line_counter = 0;
                    max_colour = 0;
                } else if (lhe_line[0] == std::string("#")[0]) {
                    ;
                } else {
                    if (event_line_counter == 0){
                        lhe_line = "#" + lhe_line;
                        lhe_headers.push_back(lhe_line);
                    } else {
                        std::stringstream ss(lhe_line);
                        int _id1, _id2, _m1, _m2, _c1, _c2;
                        float _px, _py, _pz, _e, _m, _o1, _o2;
                        while ( ss >> _id1 >> _id2 >> _m1 >> _m2 >> _c1 >> _c2 >> _px >> _py >> _pz >> _e >> _m >> _o1 >> _o2 ){
                            _c1 = _c1 > 0 ? _c1 + 400 : _c1;
                            _c2 = _c2 > 0 ?_c2 + 400 : _c2;
                            std::ostringstream new_lhe_line;
                            new_lhe_line << std::scientific << "\t\t" << _id1 << "\t" << _id2 << "\t" << _m1 << "\t" << _m2 << "\t" << _c1 << "\t" << _c2 << " \t" << _px << "\t" << _py << "\t" << _pz << "\t" << _e << "\t" << _m << "\t" << int(_o1) << " " << int(_o2);
                            lhe_line = new_lhe_line.str();
                            max_colour = std::max(max_colour, std::max(_c1,_c2));
                        }
                        std::string add = event_line_counter > 1 ? "\n" : "";
                        lhe_line = add + lhe_line;
                        lhe_to_keep += lhe_line;
                    }
                    event_line_counter += 1;
                }
            } else {
                if  (lhe_line == "</init>") {
                    start_events = true;
                }
            }

        }
    }

    //Initialize histograms for debugging
    TH1D *x1_h = new TH1D("x1_h","x1 inclusive",1000,0.0,1.0);
    TH1D *mcTot_h = new TH1D("mcTot_h","Monte Carlo Probabilities",100,0.0,MCW);
    TH1D *instantonM_h = new TH1D("instantonM_h","Instanton Transition Energy;Invariant Mass [GeV];Events / 3 GeV",100,0.0,300.0);
    TH1D *st_h = new TH1D("st_h","S_{T};S_{T} [GeV];Events / 3 GeV", 100.0 , 0.0, 300.0);
    TH1D *instantonPz_h = new TH1D("instantonPz_h","Instanton p_{z};p_{z} [GeV];Events / 100 GeV",80,-4000.0,4000.0);
    TH1D *nd_h = new TH1D("nd_h","Daughter multiplicity;Daughter multiplicity;Events", 100.0 , 0.0, 100.0);
    TH1D *outID_h = new TH1D("outID_h","Outgoing PDG IDs;PDG ID;Entries",33,-16.5,16.5);
    TH1D *p1x_h = new TH1D("p1x_h","Parton 1 Momentum Fraction;x_{1};Events / 0.01",60,0.4,1.0);
    TH1D *p1id_h = new TH1D("p1id_h","Parton 1 PDG ID;PDG ID;Events",13,-6.5,6.5);
    TH1D *rapidity_h = new TH1D("instantonRapidity_h","Instanton rapidity",100,-8,8);
    TH2D *inQid_h = new TH2D("inQid_h","Colliding Parton Species;Parton 2 PDG ID;Parton 1 PDG ID",11,-5.5,5.5,11,-5.5,5.5);
    TH2D *frac2D_h = new TH2D("frac2D_h","Parton Momentum Fractions;x_{2};x_{1}",60,0.4,1.0,60,0.4,1.0);

    vector<TH1D> pt_hv;
    vector<TH1D> eta_hv;
    vector<TH1D> phi_hv;
    for(int iq = -6; iq < 7; iq++)
    {
        string nameBuf;
        string titBuf;
        titBuf = Form("Quark %i p_{T};p_{T} [GeV];Entries / 20 GeV",iq);
        if(iq < 0) nameBuf = Form("pt_iqm%i_h",int(fabs(iq)));
        else nameBuf = Form("pt_iqp%i_h",int(fabs(iq)));
        TH1D hBufpt(nameBuf.c_str(),titBuf.c_str(),250,0.0,5000.0);
        pt_hv.push_back(hBufpt);

        titBuf = Form("Quark %i #eta;#eta;Entries / 0.1",iq);
        if(iq < 0) nameBuf = Form("eta_iqm%i_h",int(fabs(iq)));
        else nameBuf = Form("eta_iqp%i_h",int(fabs(iq)));
        TH1D hBufeta(nameBuf.c_str(),titBuf.c_str(),100,-5,5);
        eta_hv.push_back(hBufeta);

        titBuf = Form("Quark %i #phi;#phi;Entries / 0.1 #pi",iq);
        if(iq < 0) nameBuf = Form("phi_iqm%i_h",int(fabs(iq)));
        else nameBuf = Form("phi_iqp%i_h",int(fabs(iq)));
        TH1D hBufphi(nameBuf.c_str(),titBuf.c_str(),20,-1.0*TMath::Pi(),TMath::Pi());
        phi_hv.push_back(hBufphi);
    }

    //Initialize TTree to save event info
    double eta_rms = 0;
    double pt_weighted_eta_rms = 0;
    double eta_mean = 0;
    double pt_weighted_eta_mean = 0;
    std::vector<double> eta_daughters;
    std::vector<double> pt_daughters;
    TTree *myT = new TTree("mcTree","mcTree");
    myT->Branch("daughtersPt",&daughtersPt); 
    myT->Branch("daughtersEta",&daughtersEta); 
    myT->Branch("daughtersPhi",&daughtersPhi); 
    myT->Branch("daughtersE",&daughtersE); 
    myT->Branch("daughtersE_com",&daughtersE_com); 
    myT->Branch("daughtersID",&daughtersID); 
    myT->Branch("weight",&weight); 
    myT->Branch("pz",&pz); 
    myT->Branch("x1",&x1); 
    myT->Branch("x2",&x2); 
    myT->Branch("rapidity",&rapidity);
    myT->Branch("iq1",&iq1); 
    myT->Branch("iq2",&iq2); 
    myT->Branch("Q2",&Q2); 
    myT->Branch("LHEScale2",&Q2MAX); 
    myT->Branch("momM",&momM); 
    myT->Branch("nVetoMPI",&nveto); 
    myT->Branch("inst_per_loop",&NI_THIS); 
    myT->Branch("veto_rate",&veto_rate); 
    myT->Branch("inv_veto_rate",&inv_veto_rate); 
    myT->Branch("eta_rms",&eta_rms); 
    myT->Branch("pt_weighted_eta_rms",&pt_weighted_eta_rms); 

    int pdfN = 0;
    int veto_counter = 0;


    while(NF < Nevt)//Main event generation loop
    {
        //Make sure everything is reset from the last event
        daughtersPt.clear();
        daughtersEta.clear();
        daughtersPhi.clear();
        daughtersE.clear();
        daughtersE_com.clear();
        daughtersID.clear();

        std::string random_lhe_info = "";
        std::string random_lhe_old_header = "";
        int random_lhe_nparts = 0;
        vector<particle> fileParts;
        int partIdStartSecondLoop = 0;
        int iline = 501;
        bool veto_this_event = false;

        if (do_poisson)
        {
            NINST = 0;
            float rand_inst_draw = rand.Uniform(0,1);
            for( int i = 0; i < poisson_cdf.size(); i++ ){
                NINST = i;
                if (rand_inst_draw < poisson_cdf[i]){
                    break;
                }
            }
            if (NINST == 0 ){
                continue;
            }
        }

        int random_pos = rand.Integer(mass_vals.size());
        double random_mass = generate_first_mpi ? mass_vals[random_pos] : 0;
        double random_scale = generate_first_mpi ? pt_vals[random_pos] : 0;
        double random_nmpi = generate_first_mpi ? mpi_vals[random_pos] : 0;
        double random_benhancement = generate_first_mpi ? benhancement_vals[random_pos] : 0;

        double draw_to_reject_scale = rand.Uniform(0,1);
        if (veto_small_impact_parameter) {
            int print_veto_freq = 50;
            if (draw_to_reject_scale > random_benhancement / max_benhancement ){
                veto_this_event = true;
                if (veto_counter % print_veto_freq == 0 ){
                    std::cout << " (Printing 1/" << print_veto_freq << ") Vetoed event for impact parameter/scale settings" << std::endl;
                }
                veto_counter++;
                continue;
            }
        }

        double Q2MAX = 0.0;
        int NI = 0;
        int LOOPS = 0;
        int MAXLOOPS = std::min(NINST,2);
        if (generate_first_mpi) {
            MAXLOOPS =  NINST > 0 ? 2 : 1;
        }
        nveto = 0;
        std::vector<int> inst_per_loop;
        int NfirstLoop = 1;
        int NsecondLoop = 0;
        if ( generate_first_mpi ){
            NfirstLoop = 1;
            NsecondLoop = NINST;
        } else {
            NfirstLoop = std::ceil(NINST / 2.);
            NsecondLoop = NINST - NfirstLoop;
        }
        inst_per_loop.push_back( NfirstLoop );
        inst_per_loop.push_back( NsecondLoop );
        while( LOOPS < MAXLOOPS)
        {
            bool veto_this_loop = false;
            if(LOOPS == 1)
            {
                partIdStartSecondLoop = fileParts.size();
            }
            int Nf_this = Nf;
            double x1Tot = 0;
            double x2Tot = 0;
            vector<particle> confBuf;
            NI_THIS = 0;
            //see if the event should be vetoed based on impact parameter

            while ( NI_THIS < inst_per_loop[LOOPS] )
            {
                Q2 = 0.0;
                double mcP = 1.1;
                bool mcPass = false;
                //Collide protons
                double valXSCDF;
                double x1x2;
                double valInstMass;
                double valx1CDF;
                while(!mcPass){
                    int attempts = 0;
                    if (generate_first_mpi && LOOPS == 0 ) //just take the MPI from the lhe event
                    {
                        //if ( random_nmpi < NINST ) {
                        //    veto_this_event = true;
                        //}
                        //random_pos = rand.Integer(mass_vals.size());
                        //random_mass = mass_vals[random_pos];
                        //random_scale = pt_vals[random_pos];
                        //random_nmpi = mpi_vals[random_pos];
                        //random_benhancement = benhancement_vals[random_pos];
                        random_lhe_info = lhe_events[random_pos];
                        random_lhe_nparts = lhe_nparts[random_pos];
                        random_lhe_old_header = lhe_headers[random_pos];
                        valInstMass = random_mass;
                        Q2MAX = random_scale * random_scale;
                        Nf_this = -1;
                        veto_rate = (average_veto_rate < 0) || (do_flat_veto) ? average_veto_rate: average_veto_rate * random_benhancement;
                        inv_veto_rate = 1./veto_rate;
                        veto_this_loop = true; 
                        double random_for_veto = rand.Uniform(0,1);
                        if ( random_for_veto < (NINST*veto_multiplier/(veto_rate) ) ){
                            random_lhe_info = "";
                            random_lhe_nparts = 0;
                            nveto += 1;
                        } else {
                            iline = lhe_max_colours[random_pos] + 1;
                        }
                        mcPass = true;
                    } else { //generate an actual instanton
                        while(!mcPass && attempts < 100000)
                        {
                            if ((!generate_first_mpi) || LOOPS != 0 ) 
                            {
                                bool keep_M = false;
                                while (!keep_M)
                                {
                                    //Choose x1 and x2 in proper range
                                    //cout<<"CDFThr: "<<CDFThr<<endl;
                                    //Importance sampling of the instanton mass according to parton level XS.
                                    valXSCDF = rand.Uniform(CDFThr,1);
                                    valInstMass = invertCDF(valXSCDF, ENERGYPARTON, CDF, XSPDF, LEN);
                                    // regulate as M^6/(M^6 + M0^6) where M0 is the threshold
                                    double acceptBelow = std::pow(valInstMass-ENERGYPARTON[0], thr_pow)/(std::pow(valInstMass-ENERGYPARTON[0], thr_pow) + std::pow(thr-ENERGYPARTON[0], thr_pow));
                                    double drawToAccept = rand.Uniform(0,1);
                                    keep_M = drawToAccept < acceptBelow;
                                }
                            }
                            Q2 = valInstMass * valInstMass;
                            x1x2 = Q2 / (SQRTS * SQRTS);
                            //cout<<"x1x2: "<<x1x2<<endl;
                            //After getting x1x2 from the instanton mass
                            //Importance sampling of x1 according to f(x1|x1x2) = - 1/(x1 * Ln(x1x2)), when x1~U(0,1), x2~U(0,1)
                            valx1CDF = rand.Uniform(0,1);
                            x1 = TMath::Power(x1x2, 1 - valx1CDF);
                            //cout<<"x1: "<<x1<<endl;
                            x2 = x1x2 / x1; 
                            mcP = MCW*rand.Uniform();
                            double mcTot = 0.0;
                            for(int i1 = 21; i1 < 22; i1++)
                            {
                                if(i1 == 0) continue;
                                iq1 = i1;
                                double x1p = LHApdf->xfxQ2(iq1, x1, Q2)/x1;
                                for(int i2 = 21; i2 < 22; i2++)
                                {
                                    if(i2 == 0) continue;
                                    iq2 = i2;
                                    //double x2p = pdf->parton(iq2,x2,SQRTS);
                                    double x2p = LHApdf->xfxQ2(iq2, x2, Q2)/x2;
                                    //cout<<"x1: "<<x1<<", x2: "<<x2<<", x1p: "<<x1p<<", x2p: "<<x2p<<", x1p*x2p: "<<x1p*x2p<<endl;
                                    mcTot += x1p*x2p;
                                    if(mcTot > mcP) {mcPass = true; break;}
                                }
                                if(mcPass) break;
                            }

                            //Weight the sample by pdf values of gluons at x1, x2
                            if(isweight){
                                weight = mcTot * XSIntegralThr; // pdf of the partons * integrated XS(as constant)
                                mcPass = true;
                            }
                            //For unweighted genration, mcPass is turned true with probability x1p*x2p/MCW
                            //-> hit-or-miss sampling according to the parton distribution function.
                            pdfN++;
                            x1_h->Fill(x1);
                            mcTot_h->Fill(mcTot);
                            if(maxMCtot < mcTot) {maxMCtot = mcTot; cout << "Max MC Total: " << maxMCtot << endl;}
                            attempts++;
                        }


                        x1Tot = x1Tot + x1;
                        x2Tot = x2Tot + x2;

                        //Build incoming particles, instanton, and prepare to decay
                        particle partBufThisInst1 = partBase->getParticle(iq1);
                        if(iq1 != partBufThisInst1.pid) cout << "iq1 = " << iq1 << " != partBuf.pid = " << partBufThisInst1.pid << endl;
                        partBufThisInst1.p4v.SetXYZM(0.0,0.0,x1*SQRTS/2.0,partBufThisInst1.mass);
                        particle partBufThisInst2 = partBase->getParticle(iq2);
                        partBufThisInst2.p4v.SetXYZM(0.0,0.0,x2*SQRTS/-2.0,partBufThisInst2.mass);

                        //Generate vector of outgoing fermionic configuration
                        if (! generate_first_mpi ) {
                            Q2MAX = std::max(Q2, Q2MAX);
                        }
                        float gluonQ2 = Q2*radiationScale*radiationScale;
                        vector<particle> confBufThisInst = confBuild.build(iq1,iq2,gluonQ2,rand.GetSeed(),Nf_this);

                        vector<particle> inPartsThisInst;

                        inPartsThisInst.push_back(partBufThisInst1);
                        inPartsThisInst.push_back(partBufThisInst2);

                        //Build the mother particle from incoming partons
                        particle mother;
                        mother.p4v = inPartsThisInst[0].p4v + inPartsThisInst[1].p4v;
                        mother.mass = mother.p4v.M();
                        vector<double> masses;
                        for(int i = 0; i < confBufThisInst.size(); i++)
                        {
                            masses.push_back(confBufThisInst[i].mass);
                        }
                        u1.SetXYZM(0.0,0.0,x1*SQRTS/2.0,inPartsThisInst[0].mass);
                        u2.SetXYZM(0.0,0.0,x2*SQRTS/-2.0,inPartsThisInst[1].mass);
                        mom = u1 + u2;
                        momM = mom.M();
                        pz = mom.Pz();
                        rapidity = mom.Rapidity();
                        nd = confBufThisInst.size();

                        //"Decay" mother to the generated configuration
                        Rambo ramboGeneral(confBufThisInst.size(),mom,masses,rand.GetSeed());
                        ramboGeneral.Generate();

                        //Extract Decay 4-vectors
                        double pt_sum = 0;
                        eta_rms = 0;
                        pt_weighted_eta_rms = 0;
                        pt_daughters.clear();
                        eta_daughters.clear();
                        eta_mean = 0;
                        pt_weighted_eta_mean = 0;
                        for(int ii = 0; ii < confBufThisInst.size(); ii++)
                        {
                            //TLorentzVector prod = *gen.GetDecay(ii);
                            TLorentzVector prod = *ramboGeneral.GetDecay(ii);
                            confBufThisInst[ii].p4v = prod;
                            confBufThisInst[ii].m1 = 1 + partIdStartSecondLoop +  random_lhe_nparts;
                            confBufThisInst[ii].m2 = 2 + partIdStartSecondLoop + random_lhe_nparts;
                            int kinI = confBufThisInst[ii].pid + 6;
                            if(fabs(confBufThisInst[ii].pid) < 7) 
                            {
                                pt_daughters.push_back( confBufThisInst[ii].p4v.Pt() );
                                eta_daughters.push_back( confBufThisInst[ii].p4v.Eta() );
                                eta_mean += confBufThisInst[ii].p4v.Eta();
                                pt_weighted_eta_mean += confBufThisInst[ii].p4v.Eta()*confBufThisInst[ii].p4v.Pt() ;
                                pt_sum += confBufThisInst[ii].p4v.Pt();
                                pt_hv[kinI].Fill(confBufThisInst[ii].p4v.Pt());
                                eta_hv[kinI].Fill(confBufThisInst[ii].p4v.Eta());
                                phi_hv[kinI].Fill(confBufThisInst[ii].p4v.Phi());
                            }
                            outID_h->Fill(confBufThisInst[ii].pid);
                        }
                        eta_mean /= eta_daughters.size();
                        pt_weighted_eta_mean /= pt_sum;

                        for ( int i =0; i < eta_daughters.size(); i++ )
                        {
                            eta_rms += std::pow((eta_daughters[i]-eta_mean), 2);
                            pt_weighted_eta_rms = std::pow( (eta_daughters[i]-pt_weighted_eta_mean)*pt_daughters[i], 2 );
                        }
                        eta_rms = std::pow( eta_rms/eta_daughters.size(), 0.5);
                        pt_weighted_eta_rms = std::pow( pt_weighted_eta_rms/pt_sum, 0.5);
                        for (int i=0; i<confBufThisInst.size(); i++)
                        {
                                confBuf.push_back(confBufThisInst[i]);
                        }
                    }
                }

            NI++;
            NI_THIS++;
            }
            if (!veto_this_loop) {
                //Build incoming particles, instanton, and prepare to decay
                particle partBuf1 = partBase->getParticle(iq1);
                if(iq1 != partBuf1.pid) cout << "iq1 = " << iq1 << " != partBuf.pid = " << partBuf1.pid << endl;
                partBuf1.p4v.SetXYZM(0.0,0.0,x1Tot*SQRTS/2.0,partBuf1.mass);
                particle partBuf2 = partBase->getParticle(iq2);
                partBuf2.p4v.SetXYZM(0.0,0.0,x2Tot*SQRTS/-2.0,partBuf2.mass);

                //Assign the color lines to the daughters
                int Nfdraw = Nf_this > 0 ? Nf_this : -Nf_this;
                int Nline = confBuf.size()-NI_THIS*Nfdraw+2;

                bool color_assigned = false;
                do{
                    vector<int> ipcolor;
                    vector<int> ipanticolor;
                    ipcolor.push_back(-1);
                    ipcolor.push_back(-2);
                    ipanticolor.push_back(-1);
                    ipanticolor.push_back(-2);
                    for(int i = 0; i < confBuf.size(); i++){
                        if((confBuf[i].pid > 0)&&(confBuf[i].pid < 7)) ipcolor.push_back(i);
                        else if ((confBuf[i].pid < 0)&&(confBuf[i].pid > -7)) ipanticolor.push_back(i);
                        else if (confBuf[i].pid == 21){
                            ipcolor.push_back(i);
                        ipanticolor.push_back(i);
                        }
                    }
                    for(int i = 0; i < Nline; i++){
                        int ipc = rand.Integer(ipcolor.size());
                        int ipac;
                        do{
                          ipac = rand.Integer(ipanticolor.size());
                          if(ipanticolor.size() == 1){
                              if(ipanticolor[ipac]==ipcolor[ipc])  break;
                              else color_assigned = true;
                          }
                        }
                        while(ipanticolor[ipac]==ipcolor[ipc]);
                        if(ipcolor[ipc] < 0){
                            if( ipcolor[ipc] == -1 ) partBuf1.color[1] = iline;
                            else partBuf2.color[1] = iline;
                        }
                        else{
                            confBuf[ipcolor[ipc]].color[0] = iline;
                        }
                        if(ipanticolor[ipac] < 0){
                            if( ipanticolor[ipac] == -1 ) partBuf1.color[0] = iline;
                            else partBuf2.color[0] = iline;
                        }
                        else{
                            confBuf[ipanticolor[ipac]].color[1] = iline;
                        }
                        ipcolor.erase(ipcolor.begin()+ipc);
                        ipanticolor.erase(ipanticolor.begin()+ipac);
                        iline++;
                    }
                }
                while(!color_assigned);
                vector<particle> inParts;

                inParts.push_back(partBuf1);
                inParts.push_back(partBuf2);

                fileParts.push_back(inParts[0]);
                fileParts.push_back(inParts[1]);
                st = 0;

                TVector3 boost_vector = mom.BoostVector();
                for(int i = 0; i < confBuf.size(); i++)
                {
                    TLorentzVector daughter_com = confBuf[i].p4v; 
                    daughter_com.Boost( -boost_vector );
                    daughtersPt.push_back(confBuf[i].p4v.Pt());
                    daughtersEta.push_back(confBuf[i].p4v.Eta());
                    daughtersPhi.push_back(confBuf[i].p4v.Phi());
                    daughtersE.push_back(confBuf[i].p4v.E());
                    daughtersE_com.push_back(daughter_com.E());
                    daughtersID.push_back(confBuf[i].pid);
                    fileParts.push_back(confBuf[i]);
                    st += confBuf[i].p4v.Pt();
                }
            }

        LOOPS++;
        }

        if ( (fileParts.size() == 0) && (random_lhe_nparts == 0) || veto_this_event ){
            continue;
        }


        if(weight > maxwt) 
        {
            maxwt = weight;
            cout << "MaxWt: " << maxwt << endl;
        }

        inQid_h->Fill(iq2,iq1);
        frac2D_h->Fill(x2,x1);
        instantonM_h->Fill(momM);
        instantonPz_h->Fill(pz);
        st_h->Fill(st);
        //nd_h->Fill(confBuf.size());
        p1x_h->Fill(x1);
        p1id_h->Fill(iq1);
        rapidity_h->Fill(rapidity);
        if (falseScale)
        {
            Q2MAX = Q2MAX*(scale_val*scale_val)/(thr*thr);
        } else if(fake_external_scales && !generate_first_mpi) {
            int random_pos = rand.Integer(pt_vals.size());  
            double random_scale = pt_vals[random_pos];
            Q2MAX = random_scale*random_scale;
        }
        if (use_fixed_scale) {
            Q2MAX = fixed_scale*fixed_scale;
        }
        lheF.writeEvent(fileParts,sqrt(Q2MAX), weight, partIdStartSecondLoop, random_lhe_nparts, random_lhe_info, random_lhe_old_header);
        myT->Fill();
        NF++;
        if((Nevt >= 10) && (NF%(Nevt/10) == 0)) cout << "Produced Event " << NF << "  pdfN : " << pdfN << endl;
        //cout << "Produced Event " << NF << "  pdfN : " << pdfN << endl;
    }

    cout << "Max Weight: " << maxwt << endl;

    lheF.close();
    myF->cd();
    x1_h->Write();
    mcTot_h->Write();
    inQid_h->Write();
    frac2D_h->Write();
    p1x_h->Write();
    p1id_h->Write();
    outID_h->Write();
    instantonM_h->Write();
    st_h->Write();
    nd_h->Write();
    instantonPz_h->Write();
    rapidity_h->Write();
    for(int i = 0; i < pt_hv.size(); i++)
    {
        pt_hv[i].Write();
        eta_hv[i].Write();
        phi_hv[i].Write();
    }
    myT->Write();
    myF->Close();


    return 0;
};






