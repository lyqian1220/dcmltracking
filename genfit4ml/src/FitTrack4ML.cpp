#include <iostream>
#include <vector>
#include <string>
#include <stdexcept>
#include <map>
#include "TVector3.h"
#include <TMatrixDSym.h>
#include <WireMeasurementNew.h>
#include <RKTrackRep.h>
#include <Track.h>
#include <KalmanFitterInfo.h>
#include <AbsKalmanFitter.h>
#include <KalmanFittedStateOnPlane.h>
#include <KalmanFitter.h>
#include <DAF.h>

#include "Genfit4MLUtil.h"
#include "BESIIIField.h"

int main(int argc, char *argv[])
{
    int debug = 0;

    // Get the track and hits from the command line arguments
    std::vector<Hit> hits;
    TrackCand trackCand;
    getInput(argc, argv, hits, trackCand);

    // initialize the geometry, field and wire positions etc.
    std::map<int, TVector3> endPoint1s;
    std::map<int, TVector3> endPoint2s;
    initializeGenfit(endPoint1s, endPoint2s, debug);

    // initialize the fitting setup constants
    const int nIter = 100;      // max number of iterations
    const double dPVal = 1.E-3; // convergence criterion
    const bool resort = true;
    const bool prefit = true; // make a simple Kalman iteration before the actual fit
    const bool refit = false; // if fit did not converge, try to fit again

    // initialize fitter
    genfit::AbsKalmanFitter *fitter = new genfit::DAF();
    fitter->setMaxIterations(nIter);

    // main loop
    unsigned int nEvents = 1;
    for (unsigned int iEvent = 0; iEvent < nEvents; ++iEvent)
    {
        genfit::Track *fitTrack;

        if (debug)
        {
            std::cout << "Event No. " << iEvent << std::endl;
        }

        // create track
        createTrackFromTrackCand(trackCand, fitTrack, debug);
        if (!fitTrack)
        {
            std::cerr << "Error creating track from file." << std::endl;
            exit(1);
        }
        fitTrack->checkConsistency();

        // create measurements from hits
        createMeasurementsFromHits(hits, fitTrack, endPoint1s, endPoint2s, debug);

        // do the fit
        try
        {
            if (debug)
            {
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
            exit(1);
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
            exit(1);
            continue;
        }

        genfit::TrackPoint *tp = fitTrack->getPointWithMeasurementAndFitterInfo(0, rep);
        if (tp == nullptr)
        {
            std::cout << "Track has no TrackPoint with fitterInfo! \n";
            exit(1);
            continue;
        }
        genfit::KalmanFittedStateOnPlane kfsop(*(static_cast<genfit::KalmanFitterInfo *>(tp->getFitterInfo(rep))->getBackwardUpdate()));
        if (debug)
        {
            std::cout << "state before extrapolating back to reference plane \n";
            kfsop.Print();
        }

        // extrapolate back to the reference point origin
        TVector3 pivotPoint(0.,0.,0.);
        try
        {
            rep->extrapolateToPoint(kfsop, pivotPoint, false);
        }
        catch (genfit::Exception &e)
        {
            std::cerr << "Exception, next track" << std::endl;
            std::cerr << e.what();
            exit(1);
        }

        Helix5 helix5;
        getHelix5Parameter(kfsop, rep, helix5);
        pivot(helix5, pivotPoint);
        if (debug)
        {
            kfsop.Print();
            std::cout << "helix5 origin: " << helix5.d0 << " " << helix5.phi0 << " " << helix5.kappa << " " << helix5.z0 << " " << helix5.tanl << " pt " << fabs(1. / helix5.kappa) << " momentum " << helix5.mom.Mag() << std::endl;
        }

    } // end loop over events
    return 0;
}
