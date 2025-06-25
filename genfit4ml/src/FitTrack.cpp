#include <iostream>
#include <WireMeasurementNew.h>
#include <RKTrackRep.h>
#include <Track.h>
#include <KalmanFitterInfo.h>
#include <AbsKalmanFitter.h>
#include <KalmanFittedStateOnPlane.h>
#include <FieldManager.h>
#include <TGeoManager.h>
#include <KalmanFitter.h>
#include <DAF.h>
#include <MaterialEffects.h>
#include <TGeoMaterialInterface.h>
#include "BESIIIField.h"
#include "Genfit4MLUtil.h"

bool debug = true;

int main()
{

    std::map<int, TVector3 *> endPoint1s;
    std::map<int, TVector3 *> endPoint2s;

    const int nIter = 100;      // max number of iterations
    const double dPVal = 1.E-3; // convergence criterion

    const bool resort = true;
    const bool prefit = true; // make a simple Kalman iteration before the actual fit
    const bool refit = false; // if fit did not converge, try to fit again

    const int pdg = 11; // particle pdg code

    const bool debug = true;

    // init fitter
    genfit::AbsKalmanFitter *fitter = new genfit::DAF();
    fitter->setMaxIterations(nIter);

    fs::path projectDir = getProjectRootDir();

    if (projectDir.empty())
    {
        std::cerr << "Error: Project root directory not found." << std::endl;
        return 1;
    }

    // initialize geometry
    new TGeoManager("Geometry", "BES geometry");
    auto geom_path = (projectDir / "geometry/Bes3MdcGeom_200720.root").string();
    TGeoManager::Import(geom_path.c_str());
    std::cout << "Import geometry from " << geom_path << std::endl;
    auto wire_pos_path = (projectDir / "geometry/BESIII_MDC_wire_position.txt").string();
    std::cout << "Import wire position from " << wire_pos_path << std::endl;
    readWires(wire_pos_path.c_str(), endPoint1s, endPoint2s);

    // Initialize field manager
    genfit::FieldManager::getInstance()->useCache(true, 8);
    genfit::FieldManager::getInstance()->init(new BESIIIField((projectDir / "fieldMap/2008-05-27BESIII-field-Mode4.dat").c_str(), debug));
    genfit::MaterialEffects::getInstance()->init(new genfit::TGeoMaterialInterface());

    // Get hit list file
    std::string hitListFile = (projectDir / "data/p11_hits_2.csv").string();
    std::string trackListFile = (projectDir / "data/p11_results_1.csv").string();

    genfit::Track* fitTrack;

    unsigned int nEvents = 1;
    // main loop
    for (unsigned int iEvent = 0; iEvent < nEvents; ++iEvent)
    {

        std::cout << "Event Nr. " << iEvent << " ";

        // create track
        createTrackFromFile(trackListFile, fitTrack, iEvent, pdg, debug);
        if(!fitTrack)
        {
            std::cerr << "Error creating track from file." << std::endl;
            continue;
        }
        fitTrack->checkConsistency();

        // 读取file并创建测量
        createMeasurementsFromFile(hitListFile, endPoint1s, endPoint2s, fitTrack, debug);

        // do the fit
        try
        {
            if (debug){
                std::cout << "Starting the fitter" << std::endl;
            }

            if (prefit)
            {
                genfit::KalmanFitter prefitter(1, dPVal);
                prefitter.setMultipleMeasurementHandling(genfit::weightedClosestToPrediction);
                prefitter.processTrackWithRep(fitTrack, fitTrack->getCardinalRep());
            }

            fitter->processTrack(fitTrack, resort);

            if (debug)
                std::cout << "fitter is finished!" << std::endl;
        }
        catch (genfit::Exception &e)
        {
            std::cerr << e.what();
            std::cerr << "Exception, next track" << std::endl;
            continue;
        }

        genfit::RKTrackRep *rep = static_cast<genfit::RKTrackRep *>(fitTrack->getCardinalRep());

        if (refit && !fitTrack->getFitStatus(rep)->isFitConverged())
        {
            std::cout << "Trying to fit again " << std::endl;
            fitter->processTrack(fitTrack, resort);
        }

        if (debug)
        {
            fitTrack->Print("C");
            fitTrack->getFitStatus(rep)->Print();
        }

        fitTrack->checkConsistency();

        // check if fit was successful
        if (!fitTrack->getFitStatus(rep)->isFitConverged())
        {
            std::cout << "Track could not be fitted successfully! Fit is not converged! \n";
            continue;
        }

        genfit::TrackPoint *tp = fitTrack->getPointWithMeasurementAndFitterInfo(0, rep);
        if (tp == nullptr)
        {
            std::cout << "Track has no TrackPoint with fitterInfo! \n";
            continue;
        }
        genfit::KalmanFittedStateOnPlane kfsop(*(static_cast<genfit::KalmanFitterInfo *>(tp->getFitterInfo(rep))->getBackwardUpdate()));
        if (debug)
        {
            std::cout << "state before extrapolating back to reference plane \n";
            kfsop.Print();
        }
        Helix5 helix5b;
        getHelix5Parameter(fitTrack, rep, helix5b);
        std::cout << "helix5b origin: " << helix5b.d0 << " " << helix5b.phi0 << " " << helix5b.kappa << " " << helix5b.z0 << " " << helix5b.tanl << std::endl;
        std::cout << "genfit helix5b pt " << fabs(1. / helix5b.kappa) << " momentum " << helix5b.mom.Mag() << std::endl;

        // extrapolate back to reference point.
        try
        {
            rep->extrapolateToPoint(kfsop, TVector3(0., 0., 0.));
        }
        catch (genfit::Exception &e)
        {
            std::cerr << "Exception, next track" << std::endl;
            std::cerr << e.what();
            continue;
        }
        Helix5 helix5;
        getHelix5Parameter(fitTrack, rep, helix5);
        std::cout << "helix5 origin: " << helix5.d0 << " " << helix5.phi0 << " " << helix5.kappa << " " << helix5.z0 << " " << helix5.tanl << std::endl;
        std::cout << "genfit helix5 pt " << fabs(1. / helix5.kappa) << " momentum " << helix5.mom.Mag() << std::endl;

    } // end loop over events
    return 1;
}
