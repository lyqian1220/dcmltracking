#include "GenfitTrack.h"
#include "AbsTrackRep.h"
#include "FitStatus.h"
#include "GenfitMsg.h"
#include "GaudiKernel/ISvcLocator.h"
#include "GaudiKernel/Bootstrap.h"
#include "GaudiKernel/StatusCode.h"
#include "HEPUnits.h"
#include "Identifier/Identifier.h"
#include "Identifier/MdcID.h"
#include "KalmanFitterInfo.h"
#include "KalmanFittedStateOnPlane.h"
#include "SpacepointMeasurement.h"
#include "MeasuredStateOnPlane.h"
#include "McTruth/MdcMcHit.h"
#include "MdcCalibFunSvc/IMdcCalibFunSvc.h"
#include "MdcGeomSvc/IMdcGeomSvc.h"
#include "MdcRecEvent/RecMdcHit.h"
#include "MdcRecEvent/RecMdcTrack.h"
#include "MdcTrackHelper/MdcTrackHelper.h"
#include "RKTrackRep.h"
#include "StateOnPlane.h"
#include "TrackPoint.h"
#include "TrackUtil/Helix.h"
#include "WireMeasurementNew.h"
#ifdef CGEM
#include "CgemGeomSvc/ICgemGeomSvc.h"
#include "CgemRecEvent/RecCgemCluster.h"
#endif

#include "TRandom.h"
#include "TVector3.h"
#include "TLorentzVector.h"
#include "TMatrixDSym.h"
#include "TLorentzVector.h"
#include "CLHEP/Matrix/SymMatrix.h"
#include "CLHEP/Matrix/Vector.h"


class McParticle;

/// Sort MdcRecHit by flight length ?
bool sortMdcHit(SmartRef<RecMdcHit> hit1, SmartRef<RecMdcHit> hit2)
//{ return (hit1->getFltLen() < hit2->getFltLen());}
{
    return (hit1->getId() < hit2->getId());
}

const int GenfitTrack::m_PDG[2][5] = {{-11, -13, 211, 321, 2212}, {11, 13, -211, -321, -2212}};

GenfitTrack::GenfitTrack(const char *name)
    : fName(name), fTrack(nullptr), fReps(), fDebug(0)
{
}

GenfitTrack::~GenfitTrack()
{
    /// Note: track reps and points will be deleted in the destructor of track
    /// implemented in genfit::Track::Clear()
    delete fTrack;
}
bool GenfitTrack::CreateTrack(const McParticleCol &mcParticleCol)
{
    GenfitMsg::Get() << MSG::DEBUG << " CreateTrack " << endmsg;
    // debug with truth track input
    HepPoint3D mc_poca(1e9 * unit::cm, 1e9 * unit::cm, 1e9 * unit::cm);
    Hep3Vector mc_mom_poca(1e9 * unit::GeV, 1e9 * unit::GeV, 1e9 * unit::GeV);
    HepPoint3D mc_pocat(1e9 * unit::cm, 1e9 * unit::cm, 1e9 * unit::cm);
    Hep3Vector mc_mom_pocat(1e9 * unit::GeV, 1e9 * unit::GeV, 1e9 * unit::GeV);
    double initCovResPos = 100; // FIXME
    double initCovResMom = 100; // FIXME

    Event::McParticleCol::const_iterator iter_mc = mcParticleCol.begin();
    for (; iter_mc != mcParticleCol.end(); iter_mc++)
    {
        if (!(*iter_mc)->primaryParticle())
            continue;
        // now push all the primary particles into the matched list
        // FIXME match by track parameter
        if (!MdcTrackHelper::instance()->getTruthPOCAPositionAndMomentum(
                *iter_mc, mc_pocat, mc_mom_pocat))
        {
            // log << MSG::ERROR << "Could not find navigated McParticle" << endmsg;
            GenfitMsg::Get() << MSG::ERROR << "Could not find navigated McParticle" << endmsg;
            continue;
        }
        mc_poca = (*iter_mc)->initialPosition().v();
        mc_mom_poca = (*iter_mc)->initialFourMomentum().v();
        mc_poca = mc_poca * unit::mm;
        // get error matrix FIXME
        TMatrixDSym covM(5);
        for (int i = -1; i < 3; i++)
        {
            for (int j = -1; j < 3; j++)
            {
                covM(i, j) = initCovResPos * initCovResPos;
            }
        }
        for (int i = 2; i < 6; i++)
        {
            for (int j = 2; j < 6; j++)
            {
                covM(i, j) = initCovResMom * initCovResMom;
            }
        }
        GenfitMsg::Get() << MSG::DEBUG << fName << " CreateTrack with McParticle pos:"
                         << mc_poca.x() << " " << mc_poca.y() << " " << mc_poca.z() << " mom:"
                         << mc_mom_poca.mag() << " pt " << mc_mom_poca.perp() << " "
                         << mc_mom_poca.x() << " "
                         << mc_mom_poca.y() << " " << mc_mom_poca.z() << endmsg;
        if (fDebug > -1)
        {
            GenfitMsg::Get() << MSG::DEBUG << " Cov of truth track " << endmsg;
            covM.Print();
        }
        if (!hasTrack())
        {
            CreateTrack(
                TLorentzVector(mc_poca.x(), mc_poca.y(), mc_poca.z(), -1),
                TVector3(mc_mom_poca.x(), mc_mom_poca.y(), mc_mom_poca.z()), covM);
        }
    }
    return true;
}

/// create a Genfit track from track state, without trackRep
/// Initialize track with seed states
/// create a Genfit track from track state, to genfit unit
bool GenfitTrack::CreateTrack(TLorentzVector posInit, TVector3 momInit, TMatrixDSym covMInit, int pdg)
{
    TVectorD seedState(6);
    TMatrixDSym seedCov(6);

    /// seed position
    for (int i = 0; i < 3; ++i)
    {
        seedState(i) = posInit[i] * (1. / (unit::cm));
        // yzhang TODO from covMInit to seedCov
        double resolution = 0.1;
        seedCov(i, i) = resolution * resolution;
        if (i == 2)
            seedCov(i, i) = 0.5 * 0.5;
    }

    /// seed momentum
    for (int i = 3; i < 6; ++i)
    {
        seedState(i) = momInit[i - 3] * (1. / (unit::GeV));
        // yzhang TODO from covMInit to seedCov
        seedCov(i, i) = 0.01; // pow(resolution / sqrt(3),2);
    }

    if (nullptr == fTrack)
    {
        fTrack = new genfit::Track();
    }
    fTrack->setStateSeed(seedState);
    fTrack->setCovSeed(seedCov);

    // /// Seed covariance matrix
    // for(int i = 0; i < 6; ++i) {
    //   for(int j = 0; j < 6; ++j) {
    //     seedCov(i,j)=covMInit(i,j);
    //   }
    // }
    GenfitMsg::Get() << MSG::DEBUG << fName << " CreateTrack seed pos("
                     << seedState[0] << " " << seedState[1] << " " << seedState[2] << ")cm ("
                     << seedState[3] << " " << seedState[4] << " " << seedState[5] << ")GeV " << endmsg;
    // GenfitMsg::Get()<<MSG::DEBUG<<" seedCov "<<endmsg;
    // seedCov.Print();

    ///// new a track representation and add to the track
    // AddTrackRep(pdg);
    return true;
}

/// Add a 3d SpacepointMeasurement with MC truth position smeared by sigma
bool GenfitTrack::AddSpacePointMeasurement(
    const TVectorD &pos, bool smear, double resolution, int detID, int hitID)
{

    /// Convert from BESIII unit to genfit unit
    TVectorD pos_t(3);
    pos_t(0) = pos(0) / unit::cm;
    pos_t(1) = pos(1) / unit::cm;
    pos_t(2) = pos(2) / unit::cm;
    /// smear hit position with same weight
    TVectorD pos_smeared(pos_t);
    if (smear)
    {
        for (int ii = 0; ii < 3; ii++)
        {
            pos_smeared[ii] += gRandom->Gaus(0, resolution / TMath::Sqrt(3.));
        }
    }

    /// New a SpacepointMeasurement
    TMatrixDSym hitCov(3);
    hitCov(0, 0) = resolution * resolution;
    hitCov(1, 1) = resolution * resolution;
    hitCov(2, 2) = resolution * resolution;

    GenfitMsg::Get() << MSG::DEBUG << fName << " Add space point " << hitID << " "
                     << pos_t[0] << " " << pos_t[1] << " " << pos_t[2] << "cm smeared "
                     << pos_smeared[0] << " " << pos_smeared[1] << " " << pos_smeared[2]
                     << " res " << resolution << " cm" << endmsg;

    genfit::SpacepointMeasurement *sMeas =
        new genfit::SpacepointMeasurement(pos_smeared, hitCov, detID, hitID, nullptr);
    genfit::TrackPoint *trackPoint = new genfit::TrackPoint(sMeas, fTrack);
    fTrack->insertPoint(trackPoint);

    return true;
}

/// Add a WireMeasurement
void GenfitTrack::AddWireMeasurement(double driftDistance,
                                     double driftDistanceError, const TVector3 &endPoint1,
                                     const TVector3 &endPoint2, int lrAmbig, int detID, int hitID)
{
    try
    {
        /// New a WireMeasurement
        genfit::WireMeasurementNew *wireMeas = new genfit::WireMeasurementNew(
            driftDistance, driftDistanceError, endPoint1, endPoint2, detID, hitID,
            nullptr);
        wireMeas->setMaxDistance(0.8); // 0.8 cm FIXME
        wireMeas->setLeftRightResolution(lrAmbig);

        //std::cout<<detID<<","<<driftDistance<<","<<driftDistanceError<<std::endl;
        GenfitMsg::Get() << MSG::DEBUG << fName << " Add wire measurement gid "<<detID<<" hitID " << hitID
                         << " ep1(" << endPoint1[0] << " " << endPoint1[1] << " " << endPoint1[2]
                         << ") ep2(" << endPoint2[0] << " " << endPoint2[1] << " " << endPoint2[2]
                         << ") drift " << driftDistance << " driftErr " << driftDistanceError
                         << " lr " << lrAmbig << endmsg;

        /// New a TrackPoint, create connection between measurement and trackPoint
        genfit::TrackPoint *trackPoint = new genfit::TrackPoint(wireMeas, fTrack);
        wireMeas->setTrackPoint(trackPoint);

        fTrack->insertPoint(trackPoint);
    }
    catch (genfit::Exception e)
    {
        GenfitMsg::Get() << MSG::DEBUG << fName
                         << "Add wire measurement exception" << endmsg;
        e.what();
    }
} // end of AddWireMeasurementOnTrack

/// Get MOP
bool GenfitTrack::GetMOP(int hitID,
                         genfit::MeasuredStateOnPlane &mop, genfit::AbsTrackRep *trackRep) const
{
    if (nullptr == trackRep)
        trackRep = GetRep();
    try
    {
        mop = fTrack->getFittedState(hitID, trackRep);
    }
    catch (genfit::Exception e)
    {
        e.what();
        return false;
    }
    return true;
}

/// New and add a track representation to track
genfit::RKTrackRep *GenfitTrack::AddTrackRep(int pdg)
{
    /// create a new track representation
    genfit::RKTrackRep *rep = new genfit::RKTrackRep(pdg);
    std::cout << "AddTrackRep pdg " << pdg << " fReps id " << fReps.size() + 1 << std::endl;
    fReps.push_back(rep);
    fTrack->addTrackRep(rep);
    // debug fReps size
    std::cout << "AddTrackRep pdg " << pdg << " fReps id " << fReps.size() << std::endl;
    // try{
    //   genfit::MeasuredStateOnPlane stateInit(rep);
    //   rep->setPosMomCov(stateInit, pos, mom, covM);
    // }catch(genfit::Exception e){
    //   GenfitMsg::Get() << MSG::DEBUG<<fName<<" Exception in set track status"
    //     <<endmsg;
    //   std::cout<<e.what()<<std::endl;
    //   return false;
    // }
    return rep;
}

/// Get the position from genfit::Track::getStateSeed
const TLorentzVector GenfitTrack::GetSeedStatePos() const
{
    TVectorD seedStat(6);
    seedStat = fTrack->getStateSeed();
    TVector3 p(seedStat[0], seedStat[1], seedStat[2]);
    p = p * unit::cm;
    TLorentzVector pos(p[0], p[1], p[2], 9999); // FIXME
    return pos;
}

/// Get the momentum from genfit::Track::getStateSeed
const TVector3 GenfitTrack::GetSeedStateMom() const
{
    TVectorD seedStat(6);
    seedStat = fTrack->getStateSeed();
    TVector3 mom(seedStat[3], seedStat[4], seedStat[5]);
    return mom * unit::GeV;
}

/// Get the seed states of momentum and position
void GenfitTrack::GetSeedStateMom(TLorentzVector &pos, TVector3 &mom) const
{
    TVectorD seedStat(6);
    seedStat = fTrack->getStateSeed();
    mom = TVector3(seedStat[3], seedStat[4], seedStat[5]) * unit::GeV;
    seedStat = fTrack->getStateSeed();
    TVector3 p = TVector3(seedStat[0], seedStat[1], seedStat[2]) * unit::cm;
    pos.SetXYZT(p[0], p[1], p[2], 9999); // FIXME time
}

/// Test the fit result FIXME
bool GenfitTrack::FitSuccess(int repID) const
{

    genfit::FitStatus *fitStatus = fTrack->getFitStatus(GetRep(repID));

    /// Test fitting converged
    if (!fitStatus->isFitted() || !fitStatus->isFitConverged() || fitStatus->isFitConvergedFully())
    {
        GenfitMsg::Get() << MSG::DEBUG << fName << "Fitting is failed... isFitted "
                         << fitStatus->isFitted() << " , isFitConverged "
                         << fitStatus->isFitConverged() << ", isFitConvergedFully "
                         << fitStatus->isFitConvergedFully() << endmsg;
        return false;
    }

    double chi2 = fitStatus->getChi2();
    double ndf = fitStatus->getNdf();
    GenfitMsg::Get() << MSG::INFO << "Fit result: chi2 " << chi2 << " ndf " << ndf
                     << " chi2/ndf = " << chi2 / ndf << endmsg;

    /// Test fitting chi2
    if (chi2 <= 0)
    {
        GenfitMsg::Get() << MSG::DEBUG << fName << "Fit result might be wrong (chi2,ndf) = (" << chi2 << "," << ndf << ")" << endmsg;
        return false;
    }
    return true;
}

void GenfitTrack::SetDebug(int debug, int PidType)
{
    std::cout << " fRep.size" << fReps.size() << std::endl;
    fDebug = debug;
    GenfitMsg::Get() << MSG::DEBUG << fName << " Set debug level " << debug
                     << " for trackRep " << PidType << " rep " << fReps[PidType] << endmsg;
    fReps[PidType]->setDebugLvl(debug); // FIXME when no 5 trackReps
}

void GenfitTrack::PrintSeed() const
{
    TLorentzVector pos = GetSeedStatePos();
    TVector3 mom = GetSeedStateMom();
    Print(pos, mom);
    GenfitMsg::Get() << MSG::DEBUG << fName << " NumPoints " << GetNumPoints() << endmsg;
}

void GenfitTrack::PrintFitted(int repID) const
{
    TLorentzVector fittedPos;
    TVector3 fittedMom;
    TMatrixDSym cov;

    GenfitMsg::Get() << MSG::DEBUG << fName << "PrintFitted nHit="
                     << fTrack->getNumPoints() << endmsg;
    for (unsigned int iHit = 0; iHit < fTrack->getNumPoints(); iHit++)
    {
        if (GetPosMomCovMOP((int)iHit, fittedPos, fittedMom, cov, repID))
        {
            // Print(fittedPos,fittedMom,to_string(iHit).c_str());//TODO
        }
        else
        {
            GenfitMsg::Get() << MSG::DEBUG << fName << "Hit " << iHit
                             << " have no fitter info" << endmsg;
        }
    }
}

/// Print track information
void GenfitTrack::Print(TLorentzVector pos, TVector3 mom,
                        const char *comment) const
{
    TVector3 pglo = pos.Vect();
    TVector3 mglo = mom;

    // TODO
    GenfitMsg::Get() << MSG::DEBUG << fName << " " << comment << endmsg;

    if (fDebug > 1)
    {
        for (unsigned int i = 0; i < fReps.size(); i++)
        {
            fReps[i]->Print();
        }
    }
    // for(unsigned int i=0; i<fTrack->getNumPoints(); i++){
    //   fTrack->getPoint(i)->Print();
    // }
}

/// Get position, momentum, cov on plane of hitID-th hit
bool GenfitTrack::GetPosMomCovMOP(int hitID, TLorentzVector &pos,
                                  TVector3 &mom, TMatrixDSym &cov, int repID) const
{
    TVector3 p;
    genfit::MeasuredStateOnPlane mop;
    if (!GetMOP(hitID, mop, GetRep(repID)))
        return false;
    mop.getPosMomCov(p, mom, cov);
    pos.SetVect(p * unit::cm);
    pos.SetT(9999); // FIXME
    mom = mom * (unit::GeV);
    // FIXME
    // TrackingUtils::CovConvertUnit(cov, unit::cm, unit::GeV);
    return true;
}

int GenfitTrack::GetNumPointsWithFittedInfo(int repID, bool biased) const
{
    int nHitWithFittedInfo = 0;
    int nHit = fTrack->getNumPointsWithMeasurement();
    for (int i = 0; i < nHit; i++)
    {
        if (nullptr != fTrack->getPointWithFitterInfo(i, GetRep(repID)))
        {
            nHitWithFittedInfo++;
        }
    }
    return nHitWithFittedInfo;
}

bool GenfitTrack::GetFittedStateFirstHit(Helix &helix, int repID, bool biased) const
{
    return GetPointWithFitterInfo(helix, 0, repID, biased);
    return true;
}

bool GenfitTrack::GetFittedStateLastHit(Helix &helix, int repID, bool biased) const
{
    return GetPointWithFitterInfo(helix, -1, repID, biased);
    return true;
}

bool GenfitTrack::GetPointWithFitterInfo(Helix &helix, int i, int repID, bool biased) const
{
    // check number of hit with fitter info
    if (GetNumPointsWithFittedInfo(repID) <= 2){
        return false;
    }

    // get track rep
    genfit::AbsTrackRep *rep = GetRep(repID);
    if (nullptr == rep)
        return false;

    // get first or last measured state on plane
    genfit::MeasuredStateOnPlane mop;
    try
    {
        mop = fTrack->getFittedState(i, rep, biased);
    }
    catch (genfit::Exception e)
    {
        std::cout << " GetNumPointsWithFittedInfo " << GetNumPointsWithFittedInfo(repID)
                  << " no TrackPoint with fitted info " << std::endl;
        GenfitMsg::Get() << MSG::DEBUG << fName << "Exception in GetFittedState" << endmsg;
        std::cout << e.what() << std::endl;
        return false;
    }

    // get state
    TVector3 p;
    TLorentzVector pos;
    TVector3 mom;
    TMatrixDSym cov;
    mop.getPosMomCov(p, mom, cov);
    TLorentzVector p3(p.X() * unit::cm, p.Y() * unit::cm, p.Z() * unit::cm, 0);
    mom = mom * (unit::GeV);

    /// Track status at hit i
    Helix *helixTemp = new Helix(HepPoint3D(p3.X(), p3.Y(), p3.Z()),
                                 Hep3Vector(mom.X(), mom.Y(), mom.Z()), GetPDGCharge(repID));
    helix = *helixTemp;
    delete helixTemp;

    return true;
}

// Get point with fitter info
int GenfitTrack::GetDetIDWithFitterInfo(int hitID, int idRaw) const
{
    return fTrack->getPointWithFitterInfo(hitID)->getRawMeasurement(idRaw)->getDetId();
}

const genfit::FitStatus *
GenfitTrack::GetFitStatus(int repID) const
{
    return fTrack->getFitStatus(GetRep(repID));
}

// Create a Genfit track with BESIII RecMdcTrack
bool GenfitTrack::CreateTrack(const RecMdcTrack &recMdcTrack, double eventStartTime)
{
    GenfitMsg::Get() << MSG::DEBUG << fName << " CreateTrack FromRecTrack "
                     << recMdcTrack.trackId() << " eventStartTime " << eventStartTime << endmsg;
    // get track parameters from RecMdcTrack
    HepPoint3D recMdcTrackPocaPos = recMdcTrack.poca();
    CLHEP::Hep3Vector recMdcTrackPocaMom = recMdcTrack.p3();

    HepPoint3D firstLayerPos(1e9, 1e9, 1e9);
    Hep3Vector firstLayerMom(1e9, 1e9, 1e9);

    // Pivot to first layer to avoid correction of beam pipe
    MdcTrackHelper::instance()->pivotToMdcFirstLayer(recMdcTrack, firstLayerPos,
                                                     firstLayerMom);
    GenfitMsg::Get() << MSG::DEBUG << "seedPos poca " << recMdcTrackPocaPos.x() << " " << recMdcTrackPocaPos.y() << " " << recMdcTrackPocaPos.z() << endmsg;
    GenfitMsg::Get() << MSG::DEBUG << "seedMom poca " << recMdcTrackPocaMom.x() << " " << recMdcTrackPocaMom.y() << " " << recMdcTrackPocaMom.z() << endmsg;

    TLorentzVector seedPos(firstLayerPos.x(), firstLayerPos.y(), firstLayerPos.z(), eventStartTime);
    TVector3 seedMom(firstLayerMom.x(), firstLayerMom.y(), firstLayerMom.z());

    GenfitMsg::Get() << MSG::DEBUG << "CreateTrack " << endmsg;
    GenfitMsg::Get() << MSG::DEBUG << "seedPos " << firstLayerPos.x() << " " << firstLayerPos.y() << " " << firstLayerPos.z() << endmsg;
    GenfitMsg::Get() << MSG::DEBUG << "seedMom " << firstLayerMom.x() << " " << firstLayerMom.y() << " " << firstLayerMom.z() << endmsg;

    // get error matrix FIXME
    CLHEP::HepSymMatrix recMdcTrackErr = recMdcTrack.err();
    TMatrixDSym covM(5);
    for (int i = 0; i < 5; i++)
    {
        for (int j = 0; j < 5; j++)
        {
            covM(i, j) = recMdcTrackErr.fast(i, j); // FIXME
            GenfitMsg::Get() << MSG::DEBUG << "RecCov i,j " << i << " " << j << " " << covM(i, j) << endmsg;
        }
    }

    /// Create a genfit track with seed
    if (!GenfitTrack::CreateTrack(seedPos, seedMom, covM))
    {
        GenfitMsg::Get() << MSG::ERROR << " Error in CreateTrack" << endmsg;
        return false;
    }
    else
    {
        GenfitMsg::Get() << MSG::DEBUG << "CreateTrack " << endmsg;
    }
    return true;
} // end of CreateTrack

/// Add a track rep with PidType of int from 0-4
bool GenfitTrack::AddTrackRep(int PidType, int charge)
{
    if (nullptr == GenfitTrack::GetTrack())
    {
        return false;
    }
    AddTrackRep(charge > 0 ? m_PDG[0][PidType] : m_PDG[1][PidType]);
    return true;
} // end of AddTrackRepOfPidType

/// Add a RecMdcHit to track
bool GenfitTrack::AddMdcHit(const RecMdcTrack *recMdcTrack, bool useRecLRAmbig)
{

    HitRefVec hits = recMdcTrack->getVecHits();

    std::sort(hits.begin(), hits.end(), sortMdcHit);
    int nHits = hits.size();
    for ( int i = 0; i < nHits; ++i )
    {
        RecMdcHit* recHit = hits[i];
        const MdcGeoWire *wire = GetMdcGeomSvc()->Wire(
            MdcID::layer(recHit->getMdcId()), MdcID::wire(recHit->getMdcId()));
        HepPoint3D backWard = wire->Backward() * unit::mm;
        HepPoint3D forWard = wire->Forward() * unit::mm;

        double driftDistance = 1e9;
        if (0 == recHit->getFlagLR())
        {
            driftDistance = fabs(recHit->getDriftDistLeft() * unit::cm); // cm
        }
        else
        {
            driftDistance = fabs(recHit->getDriftDistRight() * unit::cm); // cm
        }
        double driftDistanceError = GetMdcCalibFunSvc()->getSigma(
                                        MdcID::layer(recHit->getMdcId()), recHit->getFlagLR(),
                                        fabs(recHit->getDriftDistLeft() * unit::mm)) *
                                    unit::mm; // yzhang FIXME

        int lrAmbig = 0;
        if (useRecLRAmbig)
            recHit->getFlagLR() == 0 ? lrAmbig = -1 : lrAmbig = 1;

        //GenfitMsg::Get() << MSG::DEBUG << "AddMdcWireMeasurement " << recHit->getId() << "("
        //                 << MdcID::layer(recHit->getMdcId()) << "," << MdcID::wire(recHit->getMdcId())
        //                 << ") forward(" << forWard.x() << "," << forWard.y() << "," << forWard.z()
        //                 << ") backward(" << backWard.x() << "," << backWard.y() << "," << backWard.z()
        //                 << "),drift distance=" << driftDistance << "cm err " << driftDistanceError << " lr "
        //                 << lrAmbig << " rec lr " << recHit->getFlagLR() << " fltLen " << recHit->getFltLen() << endmsg;
        int gid = mdcGeomSvc->Wire(MdcID::layer(recHit->getMdcId()),MdcID::wire(recHit->getMdcId()))->Id();

        /**
         * select how to resolve the left/right ambiguity:
         * -1: negative (left) side on vector (wire direction) x (track direction)
         * 0: mirrors enter with same weight, DAF will decide.
         * 1: positive (right) side on vector (wire direction) x (track direction)
         * where the wire direction is pointing from endPoint1 to endPoint2
         */
        /// Add a WireMeasurement
        AddWireMeasurement(driftDistance, driftDistanceError,
                           TVector3(forWard.x(), forWard.y(), forWard.z()),
                           TVector3(backWard.x(), backWard.y(), backWard.z()),
                           lrAmbig, gid, recHit->getId());
    } // end loop over rec Mdc hit

    return true;
} // end of AddMdcHit

bool GenfitTrack::AddMdcTruthHit(const MdcMcHitCol &mdcMcHitCol, bool useRecLRAmbig)
{
    Event::MdcMcHitCol::const_iterator iter_mcHit = mdcMcHitCol.begin();
    for (int id = 0; iter_mcHit != mdcMcHitCol.end(); iter_mcHit++, id++)
    {
        const MdcMcHit *mcHit = *iter_mcHit;
        /// Add a 7d wire measurement: Wire forWard(x,y,z),backWard(x,y,z)
        /// and the drift distance

        // Get wire endplate positions
        const MdcGeoWire *wire = GetMdcGeomSvc()->Wire(
            MdcID::layer(mcHit->identify()), MdcID::wire(mcHit->identify()));
        HepPoint3D backWard = wire->Backward() * unit::mm;
        HepPoint3D forWard = wire->Forward() * unit::mm;

        // drift distance
        double driftDistance = 1e9;
        if (0 == mcHit->getPositionFlag())
        {
            driftDistance = fabs(mcHit->getDriftDistance() * unit::mm); // cm
        }
        else
        {
            driftDistance = fabs(mcHit->getDriftDistance() * unit::mm); // cm
        }
        // drift distance error
        double driftDistanceError = GetMdcCalibFunSvc()->getSigma(
                                        MdcID::layer(mcHit->identify()), mcHit->getPositionFlag(),
                                        fabs(mcHit->getDriftDistance() * unit::mm)) *
                                    unit::mm;

        // left right ambiguity flag
        int lrAmbig = 0;
        if (useRecLRAmbig)
            mcHit->getPositionFlag() == 0 ? lrAmbig = -1 : lrAmbig = 1;

        /**
         * select how to resolve the left/right ambiguity:
         * -1: negative (left) side on vector (wire direction) x (track direction)
         * 0: mirrors enter with same weight, DAF will decide.
         * 1: positive (right) side on vector (wire direction) x (track direction)
         * where the wire direction is pointing from endPoint1 to endPoint2
         */
        /// Add a WireMeasurement
        double sigma = 0.013;
        double smearedDriftDistance = driftDistance;
        smearedDriftDistance = driftDistance + gRandom->Gaus(0, sigma);
        //GenfitMsg::Get() << MSG::DEBUG << "AddMdcTruthHitOnTrack " << "("
        //                 << MdcID::layer(mcHit->identify()) << "," << MdcID::wire(mcHit->identify())
        //                 << ") forward(" << forWard.x() << "," << forWard.y() << "," << forWard.z()
        //                 << ") backward(" << backWard.x() << "," << backWard.y() << "," << backWard.z()
        //                 << "),drift distance=" << driftDistance << "cm err " << driftDistanceError << " lr "
        //                 << lrAmbig << " smear dd " << smearedDriftDistance << " sigma " << sigma
        //                 << endmsg;

        // if(smearedDriftDistance <0) return false;

        AddWireMeasurement(smearedDriftDistance, sigma,
                           TVector3(forWard.x(), forWard.y(), forWard.z()),
                           TVector3(backWard.x(), backWard.y(), backWard.z()),
                           lrAmbig, mcHit->identify().get_value(), id);
    }

    return true;
}
#ifdef CGEM
bool GenfitTrack::AddCgemCluster(RecMdcTrack &recMdcTrack)
{
    ///---------------------------------------
    /// Add cgem cluster measurements to track
    ///---------------------------------------
    ClusterRefVec clusterRefVec = recMdcTrack->getVecClusters();
    ClusterRefVec::iterator it_clusterRefVec = clusterRefVec.begin();
    for (int iCluster = 0; it_clusterRefVec != clusterRefVec.end();
         it_clusterRefVec++, iCluster++)
    {
        if (genfitTrack->AddCgemMeasurement(*(*it_clusterRefVec)))
        {
            log << MSG::DEBUG << "AddCgemMeasurementOnTrack " << iCluster << endmsg;
        }
    } // end loop over rec Cgem cluster
}
#endif

/// Store track to TDS
bool GenfitTrack::StoreKalTrack(int PidType, const RecMdcTrack &recMdcTrack, RecMdcKalTrack *recMdcKalTrack,
                                RecMdcKalHelixSeg *recMdcKalHelixSeg, Helix &pocaHelix) const
{
    GenfitMsg::Get() << MSG::DEBUG << fName << " Store Kal track with pid " << PidType << endmsg;

    if (nullptr == GetTrack())
    {
        return false;
    }

    const genfit::FitStatus *fitState = GetFitStatus(PidType);
    if (nullptr == fitState)
    {
        return false;
    }

    int nSterForward = 0;       // TODO number of stereo layers
    int nSterBackward = 0;      // TODO number of stereo layers
    int firstLayerForward = 0;  // TODO
    int firstLayerBackward = 0; // TODO
    int lastLayerForward = 0;   // TODO
    int lastLayerBackward = 0;  // TODO
    int nLayer = 0;             // TODO
    int nHitFitted = GetTrack()->getNumPoints() - fitState->getNFailedPoints();
    double trackLengthFromPOCA2LastHit = 0.;
    double tofFromPOCA2LastHit = 0.;
    double pathLengthOnLayer[43] = {0};
    double pathSM = 0.;
    double fiTerm = 0.;
    HepPoint3D lastHitPosition(0, 0, 0);

    /// Track status at first hit
    Helix firstHitHelix(HepPoint3D(0, 0, 0), Hep3Vector(0, 0, 0), 1);
    GetFittedStateFirstHit(firstHitHelix, PidType);

    // /// Track status at POCA
    // Helix pocaHelix;
    // GetFittedStatePOCA(pocaHelix,PidType);

    /// Track status at last hit
    Helix lastHitHelix(HepPoint3D(0, 0, 0), Hep3Vector(0, 0, 0), 1);
    GetFittedStateLastHit(lastHitHelix, PidType);

    /// Create RecMdcKalTrack if not exist
    recMdcKalTrack->setTrackId(recMdcTrack.trackId());

    // charge
    recMdcKalTrack->setCharge(fitState->getCharge(), PidType);
    // fit status
    // convention: -1:as default; 0:kalfit OK; 1: kalfit abandoned FIXME
    recMdcKalTrack->setStat(0, FORWARD_FILTER, PidType);  // 0 for fit Success
    recMdcKalTrack->setStat(0, BACKWARD_FILTER, PidType); // 0 for fit Success
    // number of stereo layers forward and backward filter
    recMdcKalTrack->setNster(nSterForward, FORWARD_FILTER, PidType);
    recMdcKalTrack->setNster(nSterBackward, BACKWARD_FILTER, PidType);
    // first layer
    recMdcKalTrack->setFirstLayer(firstLayerForward, FORWARD_FILTER, PidType);
    recMdcKalTrack->setFirstLayer(firstLayerBackward, BACKWARD_FILTER, PidType);
    // last layer
    recMdcKalTrack->setLastLayer(lastLayerForward, FORWARD_FILTER, PidType);
    recMdcKalTrack->setLastLayer(lastLayerBackward, BACKWARD_FILTER, PidType);
    // mass
    recMdcKalTrack->setMass(MASS[PidType], PidType); // FIXME
    // chisq
    recMdcKalTrack->setChisq(fitState->getChi2(), FORWARD_FILTER, PidType);  // FIXME
    recMdcKalTrack->setChisq(fitState->getChi2(), BACKWARD_FILTER, PidType); // FIXME
    // pxy
    recMdcKalTrack->setPxy(pocaHelix.pt(), PidType);
    // px
    recMdcKalTrack->setPx(pocaHelix.momentum().x(), PidType);
    // py
    recMdcKalTrack->setPy(pocaHelix.momentum().y(), PidType);
    // pz
    recMdcKalTrack->setPz(pocaHelix.momentum().z(), PidType);
    // p
    recMdcKalTrack->setP(pocaHelix.momentum().mag(), PidType);
    // theta
    recMdcKalTrack->setTheta(pocaHelix.momentum().z() / pocaHelix.momentum().mag(), PidType); // FIXME
    // phi
    recMdcKalTrack->setPhi(pocaHelix.phi0(), PidType); // FIXME
    // x
    recMdcKalTrack->setX(pocaHelix.x().x(), PidType);
    // y
    recMdcKalTrack->setX(pocaHelix.x().y(), PidType);
    // z
    recMdcKalTrack->setX(pocaHelix.x().z(), PidType);
    // r
    recMdcKalTrack->setR(pocaHelix.radius(), PidType);
    // ndf
    recMdcKalTrack->setNdf(nHitFitted - 5, FORWARD_FILTER, PidType);  // FIXME 5 or 4? dim of track parameter
    recMdcKalTrack->setNdf(nHitFitted - 5, BACKWARD_FILTER, PidType); // FIXME
    // nhits
    recMdcKalTrack->setNhits(nHitFitted, PidType);
    // nlayer
    recMdcKalTrack->setNlayer(nLayer, PidType);
#ifdef CGEM
    recMdcKalTrack->setNCgemXCluster(nCgemXCluster, FORWARD_FILTER, PidType);
    recMdcKalTrack->setNCgemXCluster(nCgemXCluster, BACKWARD_FILTER, PidType);
    recMdcKalTrack->setNCgemVCluster(nCgemVCluster, FORWARD_FILTER, PidType);
    recMdcKalTrack->setNCgemVCluster(nCgemVCluster, BACKWARD_FILTER, PidType);
#endif
    recMdcKalTrack->setPoca(pocaHelix.x(), PidType);
    // z helix = poca helix
    std::cout << " setZHelix pocaHelix.a() " << pocaHelix.a() << " PidType " << PidType << " pocaHelix P "<< pocaHelix.momentum()<< std::endl;
    recMdcKalTrack->setZHelix(pocaHelix.a(), PidType);
    // z helix error
    recMdcKalTrack->setZError(pocaHelix.Ea(), PidType);
    // first helix
    recMdcKalTrack->setFHelix(firstHitHelix.a(), PidType);
    // first helix error matrix
    recMdcKalTrack->setFError(firstHitHelix.Ea(), PidType);
    // track path length from closest point to coord. origin to the last hit
    recMdcKalTrack->setLength(trackLengthFromPOCA2LastHit, PidType);
    // time of flight correspond to length
    recMdcKalTrack->setTof(tofFromPOCA2LastHit, PidType);
    // path length in each layer, 43 layers, no PID
    for (int iLayer = 0; iLayer < 43; ++iLayer)
    {
        recMdcKalTrack->setPathl(pathLengthOnLayer[iLayer], iLayer);
    }
    // path SM ?
    recMdcKalTrack->setPathSM(pathSM, PidType);
    // phi of last point from POCA
    recMdcKalTrack->setFiTerm(fiTerm, PidType);
    // last helix pivot ?
    recMdcKalTrack->setLPivot(lastHitHelix.x(), PidType);
    // last point position ?
    recMdcKalTrack->setLPoint(lastHitPosition, PidType);
    // last point helix
    recMdcKalTrack->setLHelix(lastHitHelix.a(), PidType);
    // last point helix error matrix
    recMdcKalTrack->setLError(lastHitHelix.Ea(), PidType);
    // mdc helix parameter
    recMdcKalTrack->setTHelix(recMdcTrack.helix());
    // mdc helix error matrix
    recMdcKalTrack->setTError(recMdcTrack.err());

    /////Create RecMdcKalHelixSeg and assign TODO
    ////loopp over fitted Hits
    // for(;;){
    //   recMdcKalHelixSeg->setResIncl(it->residual_include());
    //   recMdcKalHelixSeg->setResExcl(it->residual_exclude());
    //   recMdcKalHelixSeg->setDrIncl(it->a_include()[0]);
    //   recMdcKalHelixSeg->setFi0Incl(it->a_include()[1]);
    //   recMdcKalHelixSeg->setCpaIncl(it->a_include()[2]);
    //   recMdcKalHelixSeg->setDzIncl(it->a_include()[3]);
    //   recMdcKalHelixSeg->setTanlIncl(it->a_include()[4]);
    //   recMdcKalHelixSeg->setDrExcl(it->a_exclude()[0]);
    //   recMdcKalHelixSeg->setFi0Excl(it->a_exclude()[1]);
    //   recMdcKalHelixSeg->setCpaExcl(it->a_exclude()[2]);
    //   recMdcKalHelixSeg->setDzExcl(it->a_exclude()[3]);
    //   recMdcKalHelixSeg->setTanlExcl(it->a_exclude()[4]);
    //   recMdcKalHelixSeg->setHelixIncl(it->a_include());
    //   recMdcKalHelixSeg->setErrorIncl(it->Ea_include());
    //   recMdcKalHelixSeg->setHelixExcl(it->a_exclude());
    //   recMdcKalHelixSeg->setErrorExcl(it->Ea_exclude());
    //   recMdcKalHelixSeg->setLayerId(it->layer());
    //   recMdcKalHelixSeg->setTrackId(it->HitMdc()->rechitptr()->getTrkId());
    //   recMdcKalHelixSeg->setMdcId(it->HitMdc()->rechitptr()->getMdcId());
    //   recMdcKalHelixSeg->setFlagLR(it->HitMdc()->LR());
    //   recMdcKalHelixSeg->setTdc(it->HitMdc()->rechitptr()->getTdc());
    //   recMdcKalHelixSeg->setAdc(it->HitMdc()->rechitptr()->getAdc());
    //   recMdcKalHelixSeg->setZhit(it->HitMdc()->rechitptr()->getZhit());
    //   recMdcKalHelixSeg->setTof(it->tof());
    //   recMdcKalHelixSeg->setDocaIncl(it->doca_include());
    //   recMdcKalHelixSeg->setDocaExcl(it->doca_exclude());
    //   recMdcKalHelixSeg->setDD(it->dd());
    //   recMdcKalHelixSeg->setEntra(it->HitMdc()->rechitptr()->getEntra());
    //   recMdcKalHelixSeg->setDT(it->dt());
    // }

    return true;
} // end of StoreTrack

bool GenfitTrack::StoreMdcTrack(int PidType, const RecMdcTrack &recMdcTrack, RecMdcKalTrack *recMdcKalTrack) const
{
    GenfitMsg::Get() << MSG::DEBUG << fName << " Store Mdc track with pid " << PidType << endmsg;
    recMdcKalTrack->setTrackId(recMdcTrack.trackId());
    recMdcKalTrack->setCharge(recMdcTrack.charge(), PidType);
    // convention: -1:as default; 0:kalfit OK; 1: kalfit abandoned FIXME
    recMdcKalTrack->setStat(1, FORWARD_FILTER, PidType);  // 1 for fit failed
    recMdcKalTrack->setStat(1, BACKWARD_FILTER, PidType); // 1 for fit failed
    int nSterForward=0;//FIXME
    int nSterBackward=0;//FIXME
    int firstLayerForward=0;//FIXME
    int firstLayerBackward=0;//FIXME
    int lastLayerForward=0;
    int lastLayerBackward=0;
    int nLayer=0;
    // mass
    recMdcKalTrack->setMass(MASS[PidType], PidType); // FIXME
    // first layer
    recMdcKalTrack->setFirstLayer(firstLayerForward, FORWARD_FILTER, PidType);
    recMdcKalTrack->setFirstLayer(firstLayerBackward, BACKWARD_FILTER, PidType);
    // last layer
    recMdcKalTrack->setLastLayer(lastLayerForward, FORWARD_FILTER, PidType);
    recMdcKalTrack->setLastLayer(lastLayerBackward, BACKWARD_FILTER, PidType);
    // number of stereo layers forward and backward filter
    recMdcKalTrack->setNster(nSterForward, FORWARD_FILTER, PidType);
    recMdcKalTrack->setNster(nSterBackward, BACKWARD_FILTER, PidType);
    // stat, chisq and ndf (0 : filter ; 1 : smoother;)
    recMdcKalTrack->setMass(MASS[PidType], PidType);
    recMdcKalTrack->setChisq(recMdcTrack.chi2(), FORWARD_FILTER, PidType);
    recMdcKalTrack->setChisq(recMdcTrack.chi2(), BACKWARD_FILTER, PidType);
    recMdcKalTrack->setPxy(recMdcTrack.pxy(), PidType);
    recMdcKalTrack->setPx(recMdcTrack.px(), PidType);
    recMdcKalTrack->setPy(recMdcTrack.py(), PidType);
    recMdcKalTrack->setPz(recMdcTrack.pz(), PidType);
    recMdcKalTrack->setP(recMdcTrack.p(), PidType);
    recMdcKalTrack->setTheta(recMdcTrack.theta(), PidType);
    recMdcKalTrack->setPhi(recMdcTrack.phi(), PidType);
    recMdcKalTrack->setX(recMdcTrack.x(), PidType);
    recMdcKalTrack->setY(recMdcTrack.y(), PidType);
    recMdcKalTrack->setZ(recMdcTrack.z(), PidType);
    recMdcKalTrack->setR(recMdcTrack.r(), PidType);
    recMdcKalTrack->setNdf(recMdcTrack.ndof(), FORWARD_FILTER, PidType);
    recMdcKalTrack->setNdf(recMdcTrack.ndof(), BACKWARD_FILTER, PidType);
    recMdcKalTrack->setNhits(recMdcTrack.getNhits(), PidType);
    recMdcKalTrack->setNlayer(nLayer, PidType);
    recMdcKalTrack->setPoca(recMdcTrack.poca(), PidType);
    double helixTemp[5];
    for (int i = 0; i < 5; i++)
    {
        helixTemp[i] = recMdcTrack.helix(i);
    }
    recMdcKalTrack->setZHelix(helixTemp, PidType);
    recMdcKalTrack->setFHelix(helixTemp, PidType);
    recMdcKalTrack->setLHelix(helixTemp, PidType);
    double errTemp[15];
    for (int i = 0; i < 15; i++)
    {
        errTemp[i] = recMdcTrack.err(i);
    }
    recMdcKalTrack->setFError(errTemp, PidType);
    recMdcKalTrack->setZError(errTemp, PidType);
    recMdcKalTrack->setLError(errTemp, PidType);

    //recMdcKalTrack->setLength(trackLengthFromPOCA2LastHit, PidType);
    //recMdcKalTrack->setTof(tofFromPOCA2LastHit, PidType);
    //// path length in each layer, 43 layers, no PID
    //for (int iLayer = 0; iLayer < 43; ++iLayer)
    //{
    //    recMdcKalTrack->setPathl(pathLengthOnLayer[iLayer], iLayer);
    //}
    //// path SM ?
    //recMdcKalTrack->setPathSM(pathSM, PidType);
    //// phi of last point from POCA
    //recMdcKalTrack->setFiTerm(fiTerm, PidType);
    //// last helix pivot ?
    //recMdcKalTrack->setLPivot(lastHitHelix.x(), PidType);
    //// last point position ?
    //recMdcKalTrack->setLPoint(lastHitPosition, PidType);
    //// mdc helix parameter
    //recMdcKalTrack->setTHelix(recMdcTrack.helix());
    //// mdc helix error matrix
    //recMdcKalTrack->setTError(recMdcTrack.err());

    return true;
}

IMdcCalibFunSvc *GenfitTrack::GetMdcCalibFunSvc()
{
    if (nullptr == mdcCalibFunSvc)
    {
        StatusCode sc = Gaudi::svcLocator()->service("MdcCalibFunSvc", mdcCalibFunSvc);
        if (nullptr == mdcCalibFunSvc)
        {
            GenfitMsg::Get() << MSG::FATAL
                             << "Could not load MdcCalibFunSvc in GenfitTrack!" << endmsg;
        }
    }
    return mdcCalibFunSvc;
}

IMdcGeomSvc *GenfitTrack::GetMdcGeomSvc()
{
    if (nullptr == mdcGeomSvc)
    {
        StatusCode sc = Gaudi::svcLocator()->service("MdcGeomSvc", mdcGeomSvc);
        // Initialize MdcGeomSvc
        if (nullptr == mdcGeomSvc)
        {
            GenfitMsg::Get() << MSG::FATAL
                             << "Could not load MdcGeomSvc in GenfitTrack!" << endmsg;
        }
    }
    return mdcGeomSvc;
}

#ifdef CGEM
CgemGeomSvc *GenfitTrack::m_cgemGeomSvc = nullptr;

CgemGeomSvc *GenfitTrack::GetCgemGeomSvc()
{
    if (nullptr == m_cgemGeomSvc)
    {
        // Initialize CgemGeomSvc
        ICgemGeomSvc *iCgemGeomSvc = nullptr;
        StatusCode sc = Gaudi::svcLocator()->service("CgemGeomSvc", iCgemGeomSvc);
        if (nullptr == iCgemGeomSvc)
        {
            GenfitMsg::Get() << MSG::FATAL
                             << "Could not load CgemGeomSvc in GenfitTrack!" << endmsg;
        }
        else
        {
            m_cgemGeomSvc = dynamic_cast<CgemGeomSvc *>(iCgemGeomSvc);
        }
    }
    return m_cgemGeomSvc;
}

/// Add a WireMeasurement from IHit, return false if corner hit skipped
bool GenfitTrack::AddCgemMeasurement(const RecCgemCluster &recCluster)
{
    // get R and phi from geometry service and rec. cluster
    double middleROfGapD = GetCgemGeomSvc()->getCgemLayer(recCluster.getlayerid())->getMiddleROfGapD() * unit::mm;
    double phiOfCluster = recCluster.getrecphi();

    // measurement postion
    TVectorD pos(3);
    pos[0] = cos(phiOfCluster) * middleROfGapD;
    pos[1] = sin(phiOfCluster) * middleROfGapD;
    pos[2] = recCluster.getRecZ() * unit::mm;

    // Add a space point measurement
    bool smear = false;
    double resolution = 0.013 * unit::cm; // FIXME, TODO
    AddSpacePointMeasurement(pos, smear, resolution,
                             recCluster.getclusterid(), recCluster.getclusterid()); // FIXME id

    GenfitMsg::Get() << MSG::DEBUG << "Add Cgem cluster " << recCluster.getclusterid()
                     << " on layer " << recCluster.getlayerid() << " pos("
                     << pos[0] << "," << pos[1] << "," << pos[2] << ")" << endmsg;
    return true;
} // end of AddCgemMeasurementOnTrack

CgemGeomSvc *GenfitTrack::GetCgemGeomSvc()
{
    if (nullptr == m_cgemGeomSvc)
    {
        // Initialize CgemGeomSvc
        ICgemGeomSvc *iCgemGeomSvc = nullptr;
        StatusCode sc = Gaudi::svcLocator()->service("CgemGeomSvc", iCgemGeomSvc);
        if (nullptr == iCgemGeomSvc)
        {
            GenfitMsg::Get() << MSG::FATAL << fName << "Could not load CgemGeomSvc" << endmsg;
        }
        else
        {
            m_cgemGeomSvc = dynamic_cast<CgemGeomSvc *>(iCgemGeomSvc);
        }
    }
    return m_cgemGeomSvc;
}
#endif
