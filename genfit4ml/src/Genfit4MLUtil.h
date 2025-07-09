#pragma once
#include <filesystem>
#include <string>
#include <TVector3.h>
#include <TMatrixDSym.h>
#include <Track.h>
#include <RKTrackRep.h>
#include <WireMeasurementNew.h>
#include <TrackPoint.h>



namespace BesUnit {
    const double millimeter  = 0.1;//1.; //yzhang
    const double mm  = millimeter;
}


namespace GenfitUnit{
    static constexpr double cm=1.;
    static constexpr double mm=0.1;
    static constexpr double um=mm*1e-3;
    static constexpr double GeV=1.;
    static constexpr double kilogauss=1.;
    static constexpr double tesla = 10.*kilogauss;
}

namespace CLHEPUnit{
    static const double millimeter  = 1.;
    static const double meter  = 1000.*millimeter;
    static const double m  = meter;
    static const double centimeter  = 10.*millimeter;
    static const double cm  = centimeter;
    static const double mm  = millimeter;
    static const double megaelectronvolt = 1. ;
    static const double eplus = 1. ;
    static const double megavolt = megaelectronvolt/eplus;
    static const double kilovolt = 1.e-3*megavolt;
    static const double     volt = 1.e-6*megavolt;
    static const double nanosecond  = 1.;
    static const double second      = 1.e+9 *nanosecond;
    static const double meter2 = meter*meter;
    static const double tesla     = volt*second/meter2;// tesla =0.001*megavolt*ns/mm2
    static const double GeV = 1.e+3*megaelectronvolt;

}

struct Hit {
    int id;
    double drift;
    double driftErr;
};

struct TrackCand {
    double px;
    double py;
    double pz;
    double x;
    double y;
    double z;
    double q;
};

struct Helix5
{
    double d0;
    double phi0;
    double kappa;
    double z0;
    double tanl;
    TVector3 pivot;
    TVector3 mom;
};

namespace fs = std::filesystem;

fs::path getProjectRootDir();
void initializeGenfit( std::map<int, TVector3> &endPoint1s, std::map<int, TVector3> &endPoint2s, int debug=0);

void createHelix(TVector3 &pos, TVector3 &mom, double charge, Helix5& helix5);
void pivot(Helix5& helix5, TVector3 newPivot);
void handler(int sig);
void readWires(const char *geomFileName, std::map<int, TVector3> &endPoint1s, std::map<int, TVector3> &endPoint2s);
void createTrackFromFile(const std::string &filename, genfit::Track*& fTrack, int lineNumber = 0, int pdg = -211, bool debug = false);
void createMeasurementsFromFile(const std::string &filename, std::map<int, TVector3> &endPoints1, std::map<int, TVector3> &endPoints2,
                                genfit::Track *fTrack, bool debug = false);
genfit::WireMeasurementNew* createWireMeasurement(Hit hit, TVector3 endPoint1, TVector3 endPoint2,
                             int iHit, genfit::TrackPoint*, bool debug = false);
void getHelix5Parameter(const genfit::Track *track, const genfit::RKTrackRep *rep, Helix5 &helix5);
void getHelix5Parameter(genfit::StateOnPlane state, const genfit::RKTrackRep *rep, Helix5 &helix5);
void createTrackFromTrackCand(const TrackCand &trackCand, genfit::Track *&fTrack, bool debug = false);
void createMeasurementsFromHits(const std::vector<Hit> &hits,
                                genfit::Track *fTrack,
                                std::map<int, TVector3> &endPoint1s,
                                std::map<int, TVector3> &endPoint2s,
                                bool debug=false);
int getInput(int argc, char *argv[], std::vector<Hit> &hits, TrackCand &trackCand, int debug=0);
