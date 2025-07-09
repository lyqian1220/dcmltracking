/////////////////////////////////////////////////////////////////
//
// This is an interface of to call genfit
// A genfit track can be created, fitted and extrapolated
// Track with BESIII track representation(s)
//
// In this file, including:
//   an interface to create an GenfitTrack
//   an interface to add MDC rec. hits to an GenfitTrack
//   an interface to add CGEM rec. clusters to an GenfitTrack
//
//   Units are following HEPUnits
//
// Authors:
//   Zhang Yao (zhangyao@ihep.ac.cn)
//
/////////////////////////////////////////////////////////////////

#pragma once
#include "GenfitTrack.h"

#include "MdcRecEvent/RecMdcHit.h"
#include "McTruth/MdcMcHit.h"
#include "McTruth/McParticle.h"
#include "MdcRecEvent/RecMdcKalTrack.h"
#include "MdcRecEvent/RecMdcKalHelixSeg.h"
#include "GenfitFitter.h"
#include <Track.h>
#include <RKTrackRep.h>
#include <KalmanFittedStateOnPlane.h>

#ifdef CGEM
#include "CgemRecEvent/RecCgemCluster.h"
#include "CgemGeomSvc/CgemGeomSvc.h"
#endif

class RecCgemCluster;
class RecMdcHit;
class IMdcGeomSvc;
class IMdcCalibFunSvc;
class RawDataProviderSvc;
class RecMdcTrack;
class TLorentzVector;
class Helix;

using namespace Event;

/// The GenfitTrack class
class GenfitTrack
{
    friend int GenfitFitter::ProcessTrack(
        GenfitTrack *track, bool resort);

    friend int GenfitFitter::ProcessTrackWithRep(
        GenfitTrack *track, int repID , bool resort);

    friend double GenfitFitter::ExtrapolateToHit(TVector3 &poca,
                                                 TVector3 &pocaDir,
                                                 TVector3 &pocaOnWire, double &doca, const GenfitTrack *track,
                                                 TVector3 pos, TVector3 mom, TVector3 end0, TVector3 end1, int debug,
                                                 int repID , bool stopAtBoundary , bool calcJacobianNoise );

    friend double GenfitFitter::ExtrapolateToCylinder(TVector3 &pos,
                                                      TVector3 &mom,
                                                      GenfitTrack *track, double radius, const TVector3 linePoint,
                                                      const TVector3 lineDirection, int hitID , int repID ,
                                                      bool stopAtBoundary , bool calcJacobianNoise );

    friend double GenfitFitter::ExtrapolateToPoint(TVector3 &pos, TVector3 &mom,
                                                   const GenfitTrack *genfitTrack, const TVector3 &point, int repID ,
                                                   bool stopAtBoundary , bool calcJacobianNoise ) const;

public:
    GenfitTrack(const char *name = "GenfitTrack");
    virtual ~GenfitTrack();

    /// Create a Genfit track
    bool CreateTrack(const McParticleCol &mcParticleCol);
    bool CreateTrack(const RecMdcTrack &recMdcTrack, double eventStartTime = 0.);
    bool CreateTrack(TLorentzVector posInit, TVector3 momInit, TMatrixDSym covMInit, int pdg = PION);
    bool AddTrackRep(int PidType, int charge);

    /// Add rec. MDC hit to track
    bool AddMdcHit(const RecMdcTrack *recMdcTrack, bool useRecLRAmbig);
    /// Add truth hit to track
    bool AddMdcTruthHit(const MdcMcHitCol &mdcMcHitCol, bool useRecLRAmbig);
    /// Add a space point measurement, return number of hits on track
    virtual bool AddSpacePointMeasurement(const TVectorD &, bool, double, int detID = -1, int hitID = -1);
    /// Add a WireMeasurement with MC truth position smeared by sigma
    virtual void AddWireMeasurement(double driftDistance, double driftDistanceError, const TVector3 &endPoint1,
                                    const TVector3 &endPoint2, int lrAmbig, int detID, int hitID);

    /// Store RecMdcKalTrack to TDS
    bool StoreKalTrack(int PidType, const RecMdcTrack &recMdcTrack, RecMdcKalTrack *recMdcKalTrack,
                       RecMdcKalHelixSeg *recMdcKalHelixSegCol, Helix &pocaHelix) const;
    /// Store RecMdcTrack to TDS
    bool StoreMdcTrack(int PidType, const RecMdcTrack &recMdcTrack, RecMdcKalTrack *recMdcKalTrack) const;

    /// Get the seed position and momentum from track
    const TLorentzVector GetSeedStatePos() const;
    const TVector3 GetSeedStateMom() const;
    void GetSeedStateMom(TLorentzVector &pos, TVector3 &mom) const;

    /// Get the fitted track status
    bool GetFittedStateFirstHit(Helix &helix, int repID = PION, bool biased = true) const;
    bool GetFittedStateLastHit(Helix &helix, int repID = PION, bool biased = true) const;
    bool GetPointWithFitterInfo(Helix &, int i, int repID = PION, bool biased = true) const; // i is the index of the hit, minus is backward seach
    bool GetPosMomCovMOP(int hitID, TLorentzVector &pos, TVector3 &mom,
                         TMatrixDSym &cov, int repID = PION) const;

    /// Get fitting status
    bool FitSuccess(int repID) const;

    /// Get number of points with fitted information
    int GetNumPointsWithFittedInfo(int repID = PION, bool biased = true) const;
    unsigned int GetNumPoints() const { return fTrack->getNumPoints(); }

    /// Get the wire infomation
    int GetDetIDWithFitterInfo(int hitID, int idRaw = PION) const;

    /// Get PDG
    int GetPDG(int id = 0) const { return fReps[id]->getPDG(); }
    int GetPDGCharge(int id = 0) const { return fReps[id]->getPDGCharge(); }

    /// Print genfit track
    void PrintSeed() const;
    void PrintFitted(int repID = 0) const;
    void Print(TLorentzVector pos, TVector3 mom, const char *comment = "") const;

    /// Set and get debug level
    void SetDebug(int debug, int PidType);

    /// Get name of this object
    const char *GetName() const { return fName; }

    const genfit::FitStatus *GetFitStatus(int repID = PION) const;

    bool hasTrack() { return (nullptr == fTrack); }

#ifdef CGEM
    bool AddCgemCluster(const RecMdcTrack &recMdcTrack);
#endif

private:
    /// Add a track representation
    genfit::RKTrackRep *AddTrackRep(int pdg);

    genfit::Track *GetTrack() const { return fTrack; }
    // status flag 0:filter 1: smoother
    enum
    {
        FORWARD_FILTER = 0,
        BACKWARD_FILTER = 1
    };
    enum
    {
        ELECTRON = 0,
        MUON = 1,
        PION = 2,
        KAON = 3,
        PROTON = 4
    };

    const double MASS[5] = {0.000510999, 0.105658, 0.139568, 0.493677, 0.938272};
    // const BesDetectorID GetBesDetectorID();

    IMdcCalibFunSvc *m_mdcCalibFunSvc{nullptr};
    IMdcGeomSvc *m_mdcGeomSvc{nullptr};
    // static BesDetectorID m_besDetectorID;

    static const int m_PDG[2][5];
    const char *fName{nullptr};

    /// Note! private functions are using genfit unit, cm and MeV
    genfit::AbsTrackRep *GetRep(int id = 0) const { return fReps[id]; }
    bool GetMOP(int hitID, genfit::MeasuredStateOnPlane &mop,
                genfit::AbsTrackRep *trackRep = nullptr) const;

    genfit::Track *fTrack;                    /// track
    std::vector<genfit::AbsTrackRep *> fReps; /// track representations
    int fDebug;                               /// debug level

    IMdcCalibFunSvc *GetMdcCalibFunSvc() const;
    IMdcGeomSvc *GetMdcGeomSvc() const;
#ifdef CGEM
    CgemGeomSvc *GetCgemGeomSvc();
    static CgemGeomSvc *m_cgemGeomSvc{nullptr};
#endif
};
