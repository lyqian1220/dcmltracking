#include <MaterialEffects.h>
#include <FieldManager.h>
#include <AbsTrackRep.h>
#include <RKTrackRep.h>
#include <StateOnPlane.h>
#include <WirePointMeasurement.h>
#include <TGeoMaterialInterface.h>
#include <TGeoManager.h>
#include <TVector3.h>
#include <iostream>
#include "Genfit4MLUtil.h"
#include "BESIIIField.h"

int extrapolateToLine(const genfit::AbsTrackRep *rep, genfit::StateOnPlane &state,
                      const TVector3 &wirePosEnd1, const TVector3 &wirePosEnd2,
                      const TVector3 &wirePocaTruth, double docaTruth)
{

    double epsilonLen = 1.E-4; // 1 mu
    double epsilonMom = 1.E-5; // 10 keV

    TVector3 linePoint = wirePosEnd1;
    TVector3 lineDirection = wirePosEnd2 - wirePosEnd1;
    TVector3 poca;
    TVector3 pocaDir;
    TVector3 pocaOnWire;
    // forth
    try
    {
        double extrapolateLength = rep->extrapolateToLine(state, wirePosEnd1, wirePosEnd2,
                                                          poca, pocaDir, pocaOnWire);
        // std::cout << " extrapolateToLine length=" << extrapolateLength << std::endl;
    }
    catch (genfit::Exception &e)
    {
        std::cerr << e.what();

        delete rep;
        return -1;
    }
    double doca = (pocaOnWire - poca).Mag();

    // compare
    if (fabs(state.getPlane()->distance(linePoint)) > epsilonLen ||
        fabs(state.getPlane()->distance(linePoint + lineDirection)) > epsilonLen ||
        (rep->getMom(state).Unit() * state.getPlane()->getNormal()) > epsilonMom)
    {

        // state.Print();
        // std::cout << "distance of linePoint to plane = " << state.getPlane()->distance(linePoint) << "\n";
        // std::cout << "direction * plane normal = " << rep->getMom(state).Unit() * state.getPlane()->getNormal() << "\n";
        delete rep;
        return -2;
    }

    delete rep;
    return 0;
}

int main(int argc, char *argv[])
{
    int debug = 1;

    // Get the track and hits from the command line arguments
    std::vector<Hit> hits;
    TrackCand trackCand;
    getInput(argc, argv, hits, trackCand);

    // initialize the geometry, field and wire positions etc.
    std::map<int, TVector3> endPoint1s;
    std::map<int, TVector3> endPoint2s;
    initializeGenfit(endPoint1s, endPoint2s, debug);

    // Initialize the track representation
    genfit::AbsTrackRep *rep;
    int pdg = 211;
    if (trackCand.q < 0)
    {
        pdg = -211;
    }
    rep = new genfit::RKTrackRep(pdg);
    rep->setDebugLvl(10);

    // Set the starting point and momentum
    genfit::StateOnPlane state(rep);
    rep->setPosMom(state, TVector3(trackCand.x, trackCand.y, trackCand.z),
                   TVector3(trackCand.px, trackCand.py, trackCand.pz));

    // Loop over the hits, create wire measurements, and do extrapolation
    double totalSigma = 0;

    int iHit = 0;
    for (auto hit : hits)
    {
        if (debug)
        {
            std::cout << "gid " << hit.id << " driftDistance " << hit.drift << " driftDistanceError " << hit.driftErr << std::endl;
        }
        genfit::SharedPlanePtr originalPlane = state.getPlane();
        genfit::StateOnPlane originalState(state);
        genfit::TrackPoint *trackPoint = nullptr;
        TVector3 endPoint1 = endPoint1s[hit.id];
        TVector3 endPoint2 = endPoint2s[hit.id];
        genfit::WireMeasurementNew *wireMeas = createWireMeasurement(hit, endPoint1, endPoint2, iHit, trackPoint, true);

        int val = extrapolateToLine(rep, originalState,
                                    endPoint1s[0], endPoint2s[0],
                                    originalPlane->getNormal(), 0.1);
        // std::cout<<" checkExtrapolateToLine returns "<<val<<std::endl;
        ++iHit;
    }

    return 0;
}
