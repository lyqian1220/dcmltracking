#include <AbsFinitePlane.h>
#include <AbsFitterInfo.h>
#include <AbsMeasurement.h>
#include <AbsTrackRep.h>
#include <ConstField.h>
#include <DetPlane.h>
#include <Exception.h>
#include <FieldManager.h>
#include <KalmanFittedStateOnPlane.h>
#include <KalmanFitterInfo.h>
#include <MeasuredStateOnPlane.h>
#include <MeasurementOnPlane.h>
#include <PlanarMeasurement.h>
#include <ProlateSpacepointMeasurement.h>
#include <RectangularFinitePlane.h>
#include <ReferenceStateOnPlane.h>
#include <SharedPlanePtr.h>
#include <SpacepointMeasurement.h>
#include <StateOnPlane.h>
#include <Tools.h>
#include <TrackCand.h>
#include <TrackCandHit.h>
#include <Track.h>
#include <TrackPoint.h>
#include <WireMeasurement.h>
#include <WirePointMeasurement.h>
#include <MaterialEffects.h>
#include <RKTools.h>
#include <RKTrackRep.h>
#include <StepLimits.h>

#include <TGeoMaterialInterface.h>
#include <TApplication.h>
#include <TCanvas.h>
#include <TDatabasePDG.h>
#include <TEveManager.h>
#include <TGeoManager.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TRandom.h>
#include <TStyle.h>
#include <TVector3.h>
#include <TROOT.h>
#include <TFile.h>
#include <TTree.h>
#include "TDatabasePDG.h"
#include <TMath.h>
#include <TString.h>

#include <vector>
#include <map>
#include <stdio.h>
#include <stdlib.h>
#include <iostream>
#include <execinfo.h>
#include <signal.h>
#include <stdlib.h>

#include "Genfit4MLUtil.h"
#include "BESIIIField.h"

int checkExtrapolateToLine(const genfit::AbsTrackRep* rep, const TVector3& pos,
                           const TVector3& mom, const TVector3& wire2_pos_end1,
                           const TVector3& wire2_pos_end2, const TVector3& wire2_poca,
                           const TVector3& wire2_pos_truth, double doca2_truth) {

    double epsilonLen = 1.E-4; // 1 mu
    double epsilonMom = 1.E-5; // 10 keV

    int pdg = 11;
    // genfit::AbsTrackRep* rep;
    // rep = new genfit::RKTrackRep(pdg);
    // rep->setDebugLvl(10);

    // TVector3 pos = wire1_poca;
    // TVector3 mom = wire1_mom;

    // std::cout<<" pos "<<pos.X()<<" "<<pos.Y()<<" "<<pos.Z()<<std::endl;
    // std::cout<<" mom "<<mom.X()<<" "<<mom.Y()<<" "<<mom.Z()<<std::endl;

    genfit::StateOnPlane state(rep);
    rep->setPosMom(state, pos, mom);

    genfit::SharedPlanePtr origPlane = state.getPlane();
    genfit::StateOnPlane origState(state);

    TVector3 linePoint = wire2_pos_end2;
    TVector3 lineDirection = (wire2_pos_end1 - wire2_pos_end2);

    std::cout<<" linePoint "<<linePoint.X()<<" "<<linePoint.Y()<<" "<<linePoint.Z()<<std::endl;
    std::cout<<" lineDirection "<<lineDirection.X()<<" "<<lineDirection.Y()<<" "<<lineDirection.Z()<<std::endl;
    TVector3 poca;
    TVector3 pocaDir;
    TVector3 pocaOnWire;
    // forth
    try {
        double extrapoLen = rep->extrapolateToLine(state, wire2_pos_end1, wire2_pos_end2, poca,
                                            pocaDir, pocaOnWire);
        std::cout<<" extrapolateToLine ext length="<<extrapoLen<<std::endl;
    }
    catch (genfit::Exception& e) {
        std::cerr << e.what();

        delete rep;
        return -1;
    }
    double doca = (pocaOnWire - poca).Mag();
    std::cout << " poca " << poca.x() << "," << poca.y() << " " << poca.z() << " doca " << doca << " doca truth "<<doca2_truth <<" diff "<<doca2_truth - doca<< std::endl;
    std::cout << " pocaOnWire       " << pocaOnWire.x() << "," << pocaOnWire.y() << " " << pocaOnWire.z() << std::endl;
    std::cout << " wire2_poca truth " << wire2_poca.x() << "," << wire2_poca.y() << " " << wire2_poca.z() << std::endl;

    std::cout<<" distance "<<state.getPlane()->distance(linePoint) << std::endl;
    // std::cout<<" momentum difference "<<rep->getMom(state).Unit() * state.getPlane()->getNormal()<< " p diff truth "<<mom.Mag() - wire2_mom.Mag()<<std::endl;


    // compare
    if (fabs(state.getPlane()->distance(linePoint)) > epsilonLen ||
            fabs(state.getPlane()->distance(linePoint+lineDirection)) > epsilonLen ||
            (rep->getMom(state).Unit() * state.getPlane()->getNormal()) > epsilonMom) {

        state.Print();

        std::cout << "distance of linePoint to plane = " << state.getPlane()->distance(linePoint) << "\n";
        std::cout << "distance of linePoint+lineDirection to plane = "
            << state.getPlane()->distance(linePoint + lineDirection) << "\n";
        std::cout << "direction * plane normal = " << rep->getMom(state).Unit() * state.getPlane()->getNormal() << "\n";
        delete rep;
        return -2;
    }

    delete rep;
    return 0;

}

int main(int argc, char *argv[])
{
    // Get the command line arguments
    std::vector<Hit> hits;
    TrackCand trackCand;
    getInput(argc, argv, hits, trackCand);

    fs::path projectDir = getProjectRootDir();

    // Init geometry
    new TGeoManager("Geometry", "BES geometry");
    auto geom_path = (projectDir / "geometry/Bes3MdcGeom_200720.root").string();
    TGeoManager::Import(geom_path.c_str());
    std::cout << "Import geometry from " << geom_path << std::endl;


    // Initialize the Material Effects
    genfit::MaterialEffects::getInstance()->init(new genfit::TGeoMaterialInterface());

    // Initialize the field manager
    genfit::FieldManager::getInstance()->useCache(true, 8);
    genfit::FieldManager::getInstance()->init(new BESIIIField((projectDir / "fieldMap/2008-05-27BESIII-field-Mode4.dat").c_str()));
    genfit::MaterialEffects::getInstance()->init(new genfit::TGeoMaterialInterface());

    // Initialize wire positions
    std::map<int, TVector3 *> endPoint1s;
    std::map<int, TVector3 *> endPoint2s;
    auto wire_pos_path = (projectDir / "geometry/BESIII_MDC_wire_position.txt").string();
    std::cout << "Import wire position from " << wire_pos_path << std::endl;
    readWires(wire_pos_path.c_str(), endPoint1s, endPoint2s);


    genfit::AbsTrackRep* rep;
    int pdg = 11;
    rep = new genfit::RKTrackRep(pdg);
    rep->setDebugLvl(10);


    // createTrackFromTrackCand(trackCand, fitTrack, pdg, debug);

    // createMeasurementsFromHits(hits, fitTrack, endPoint1s, endPoint2s, debug);


    // int val = checkExtrapolateToLine();
    // std::cout<<" checkExtrapolateToLine returns "<<val<<std::endl;


    return 0;
}
