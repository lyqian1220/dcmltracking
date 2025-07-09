#include "GenfitFitter.h"
#include "GenfitTrack.h"
#include "GenfitField.h"
#include "GenfitMsg.h"
#include "GenfitMaterialInterface.h"
#include "HEPUnits.h"

#include "GaudiKernel/StatusCode.h"

// genfit
#include <AbsKalmanFitter.h>
#include <DAF.h>
#include <FieldManager.h>
#include <KalmanFitterRefTrack.h>
#include <KalmanFitter.h>
#include <KalmanFitterInfo.h>
#include <MaterialEffects.h>
#include <MeasuredStateOnPlane.h>
#include <StateOnPlane.h>
#include <TGeoMaterialInterface.h>

#include <TGeoManager.h>

#include <iostream>

GenfitFitter::~GenfitFitter()
{
    delete fAbsKalman;
    delete fGenfitField;
    fFieldManager->destruct();
    GenfitMaterialInterface::GetInstance()->Destruct();
}

GenfitFitter::GenfitFitter(std::string type, std::string geom, std::string name)
    : fAbsKalman(nullptr), fFitterType(type), fName(name), fMinIterations(4),
      fMaxIterations(10), fDeltaPval(1e-3), fRelChi2Change(0.2), fBlowUpFactor(1e3),
      fResetOffDiagonals(true), fBlowUpMaxVal(1.e6),
      fMultipleMeasurementHandling(genfit::unweightedClosestToPredictionWire),
      fMaxFailedHits(-1), fDeltaWeight(1e-3), fAnnealingBetaStart(100),
      fAnnealingBetaStop(0.01), fAnnealingNSteps(0.01), fNoEffects(false),
      fEnergyLossBetheBloch(true), fNoiseBetheBloch(true), fNoiseCoulomb(true),
      fEnergyLossBrems(false), fNoiseBrems(false),
      fIgnoreBoundariesBetweenEqualMaterials(true), fMscModelName("GEANE"),
      fDebug(0), fHist(0)
{
    /// Using field manager and geometry for material from framework
    SetField();
    SetGeoMaterial(geom);

    /// Initialize genfit fitter
    Init();
}

void GenfitFitter::SetField()
{
    fGenfitField = new GenfitField();
    fFieldManager = genfit::FieldManager::getInstance();
    if (!fFieldManager->isInitialized())
        fFieldManager->init(fGenfitField);
}

/// Set geometry for material, use geometry from IOADatabase
void GenfitFitter::SetGeoMaterial(std::string geometryFileName)
{

    if (geometryFileName.empty())
    {
        geometryFileName = Form("%s/share/Bes3MdcGeom_200720.root", getenv("GENFITALGROOT"));
    }
    genfit::MaterialEffects::getInstance()->init(GenfitMaterialInterface::GetInstance(geometryFileName.c_str()));
}

/// initialize genfit fitter
int GenfitFitter::Init()
{
    // if(fAbsKalman) delete fAbsKalman;

    GenfitMsg::Get() << MSG::DEBUG << "Initialize GenfitFitter with " << fFitterType << endmsg;

    if (fFitterType == "DAFRef")
    {
        fAbsKalman = new genfit::DAF(true, GetDeltaPval(), GetConvergenceDeltaWeight());
    }
    else if (fFitterType == "DAF")
    {
        fAbsKalman = new genfit::DAF(false, GetDeltaPval(), GetConvergenceDeltaWeight());
    }
    else if (fFitterType == "KalmanFitter")
    {
        fAbsKalman = new genfit::KalmanFitter(GetMaxIterations());
    }
    else if (fFitterType == "KalmanFitterRefTrack")
    {
        fAbsKalman = new genfit::KalmanFitterRefTrack(GetMaxIterations());
    }
    else
    {
        fAbsKalman = nullptr;
        GenfitMsg::Get() << MSG::DEBUG << "Fitter type is invalid:" << fFitterType << endmsg;
        return -1;
    }
    GenfitMsg::Get() << MSG::DEBUG << "Fitter type is " << fFitterType << endmsg;
    fAbsKalman->setDebugLvl(fDebug);

    return 0;
}

/// Fit a track from a candidate track
int GenfitFitter::ProcessTrackWithRep(GenfitTrack *track, int repID, bool resort)
{
    GenfitMsg::Get() << MSG::DEBUG << "In ProcessTrackWithRep rep " << repID << endmsg;
    if (GetDebug() > 2)
        Print("");

    if (fDebug > 0)
    {
        GenfitMsg::Get() << MSG::DEBUG << "Print track seed " << endmsg;
        track->GetTrack()->getStateSeed().Print();
    }
    /// Do the fitting
    try
    {
        fAbsKalman->processTrackWithRep(track->GetTrack(), track->GetRep(repID),
                                        resort);
    }
    catch (genfit::Exception &e)
    {
        GenfitMsg::Get() << MSG::DEBUG << "Genfit exception caught " << endmsg;
        e.what();
        return false;
    }
    GenfitMsg::Get() << MSG::DEBUG << "End of ProcessTrackWithRep" << endmsg;
    return true;
} // End of ProcessTrackWithRep

/// Fit a track from a candidate track
int GenfitFitter::ProcessTrack(GenfitTrack *track, bool resort)
{
    GenfitMsg::Get() << MSG::DEBUG << "In ProcessTrack" << endmsg;
    if (GetDebug() > 2)
        Print("");

    /// Do the fitting
    try
    {
        fAbsKalman->processTrack(track->GetTrack(), resort); // defalt of resort=true
    }
    catch (genfit::Exception &e)
    {
        GenfitMsg::Get() << MSG::DEBUG << "Genfit exception caught " << endmsg;
        e.what();
        return false;
    }
    GenfitMsg::Get() << MSG::DEBUG << "End of ProcessTrack" << endmsg;
    return true;
} // End of ProcessTrack

void GenfitFitter::SetFitterType(const char *val)
{
    fFitterType = val;
    GenfitMsg::Get() << MSG::DEBUG << "Fitter type is " << fFitterType << endmsg;
    Init();
}

/// Extrapolate track to the cloest point of approach(POCA) to the wire of hit,
/// return StateOnPlane of this POCA
/// inputs
///  pos,mom ... position & momentum at starting point, unit= [mm]&[MeV/c]
///              (converted to [cm]&[GeV/c] inside this function)
///  hit ... destination
/// outputs poca [mm] (converted from [cm] in this function) ,global
double GenfitFitter::ExtrapolateToHit(TVector3 &poca, TVector3 &pocaDir,
                                      TVector3 &pocaOnWire, double &doca, const GenfitTrack *track,
                                      TVector3 pos, TVector3 mom,
                                      TVector3 end0, // one end of the hit wire
                                      TVector3 end1, // the orhter end of the hit wire
                                      int debug,
                                      int repID,
                                      bool stopAtBoundary,
                                      bool calcJacobianNoise)
{

    //  genfit::MeasuredStateOnPlane state = GetMOP(iPoint); // better?
    //  genfit::MeasuredStateOnPlane state = GetMOP(0);      // better?
    //  To do the extrapolation without IHitSelection, above 2 lines are not used.
    pos = pos * (1 / (unit::cm));
    mom = mom * (1 / (unit::GeV));

    // std::cout<<__LINE__<<" extrapolate to Hit pos and mom"<<std::endl;
    // pos.Print();
    // mom.Print();

    genfit::AbsTrackRep *rep = new genfit::RKTrackRep(track->GetPDG());
    rep->setDebugLvl(debug);
    genfit::MeasuredStateOnPlane state(rep);
    rep->setPosMom(state, pos, mom);

    // genfit::MeasuredStateOnPlane state(track->GetRep(repID));
    // track->GetRep(repID)->setPosMom(state, pos, mom);

    // track->PrintSeed();
    double extrapoLen(0);
    // std::cout<<" wire1 "<<std::endl;
    // end0.Print();
    // std::cout<<" wire0 "<<std::endl;
    // end1.Print();
    // std::cout<<" state "<<std::endl;
    // state.Print();

    // forth
    try
    {
        // genfit::RKTrackRep* rkRep =
        //   dynamic_cast<genfit::RKTrackRep*> (track->GetRep(repID));
        // extrapoLen = rkRep->extrapolateToLine(state, end0, end1, poca,
        //     pocaDir, pocaOnWire, stopAtBoundary, calcJacobianNoise);
        extrapoLen = rep->extrapolateToLine(state, end0, end1, poca,
                                            pocaDir, pocaOnWire, stopAtBoundary, calcJacobianNoise);
    }
    catch (genfit::Exception &e)
    {
        GenfitMsg::Get() << MSG::ERROR
                         << "Exception in GenfitFitter::ExtrapolateToHit " << e.what() << endmsg;
        return extrapoLen;
    }

    poca = poca * (unit::cm);
    pocaOnWire = pocaOnWire * (unit::cm);
    doca = (pocaOnWire - poca).Mag();
    // TODO: debug pocaOnWire
    GenfitMsg::Get() << MSG::DEBUG << " poca " << poca.x() << "," << poca.y()
                     << " " << poca.z() << " doca " << doca << endmsg;
    GenfitMsg::Get() << MSG::DEBUG << " pocaOnWire " << pocaOnWire.x()
                     << "," << pocaOnWire.y() << " " << pocaOnWire.z() << " doca " << doca << endmsg;

    delete rep;
    return extrapoLen * (unit::cm);
} // end of ExtrapolateToHit

/// Extrapolate the track to the cyliner at fixed raidus
/// position & momentum as starting point
/// position and momentum at global coordinate in HEPUnits
/// return trackLength in HEPUnits
double
GenfitFitter::ExtrapolateToCylinder(TVector3 &pos, TVector3 &mom,
                                    GenfitTrack *track, double radius, const TVector3 linePoint,
                                    const TVector3 lineDirection, int hitID, int repID,
                                    bool stopAtBoundary, bool calcJacobianNoise)
{

    double trackLength(1e9 * unit::cm);
    if (!track->GetFitStatus(repID)->isFitted())
        return trackLength;
    try
    {
        // get track rep
        genfit::AbsTrackRep *rep = track->GetRep(repID);
        if (nullptr == rep)
        {
            GenfitMsg::Get() << MSG::DEBUG << "In ExtrapolateToCylinder rep is null"
                             << endmsg;
            return trackLength * unit::cm;
        }

        // get track point with fitter info
        genfit::TrackPoint *tp =
            track->GetTrack()->getPointWithFitterInfo(hitID, rep);
        if (nullptr == tp)
        {
            GenfitMsg::Get() << MSG::DEBUG << "In ExtrapolateToCylinder TrackPoint is null" << endmsg;
            return trackLength * unit::cm;
        }

        // get fitted state on plane of this track point
        genfit::KalmanFittedStateOnPlane *state =
            static_cast<genfit::KalmanFitterInfo *>(
                tp->getFitterInfo(rep))
                ->getBackwardUpdate();

        if (nullptr == state)
        {
            GenfitMsg::Get() << MSG::DEBUG << "In ExtrapolateToCylinder "
                             << "no KalmanFittedStateOnPlane in backwardUpdate" << endmsg;
            return trackLength * unit::cm;
        }
        rep->setPosMom(*state, pos * (1 / unit::cm), mom * (1 / unit::GeV));

        /// extrapolate
        trackLength = rep->extrapolateToCylinder(*state,
                                                 radius / unit::cm, linePoint * (1 / unit::cm), lineDirection,
                                                 stopAtBoundary, calcJacobianNoise);
        // get pos&mom at extrapolated point on the cylinder
        rep->getPosMom(*state, pos, mom); // FIXME exception exist
        pos = pos * unit::cm;
        mom = mom * unit::GeV;
    }
    catch (genfit::Exception &e)
    {
        GenfitMsg::Get() << MSG::ERROR
                         << "Exception in GenfitFitter::ExtrapolateToCylinder " << e.what() << endmsg;
        trackLength = 1e9 * unit::cm;
    }
    return trackLength * unit::cm;
}

double GenfitFitter::ExtrapolateToPoint(TVector3 &pos, TVector3 &mom,
                                        const GenfitTrack *track,
                                        const TVector3 &point,
                                        int repID, // same with pidType
                                        bool stopAtBoundary,
                                        bool calcJacobianNoise) const
{
    double trackLength(1e9 * unit::cm);
    if (!track->GetFitStatus(repID)->isFitted())
        return trackLength;
    try
    {
        // get track rep
        genfit::AbsTrackRep *rep = track->GetRep(repID);
        if (nullptr == rep)
        {
            GenfitMsg::Get() << MSG::DEBUG << "In ExtrapolateToPoint rep "
                             << repID << " not exist!" << endmsg;
            return trackLength * unit::cm;
        }

        /// extrapolate to point
        // genfit::StateOnPlane state(*(&(track->GetTrack()->getFittedState(0,rep))));

        // get track point with fitter info
        genfit::TrackPoint *tp =
            track->GetTrack()->getPointWithFitterInfo(0, rep);
        if (nullptr == tp)
        {
            GenfitMsg::Get() << MSG::DEBUG << "In ExtrapolateToPoint TrackPoint is null" << endmsg;
            return trackLength * unit::cm;
        }

        // get fitted state on plane of this track point
        genfit::KalmanFittedStateOnPlane *state =
            static_cast<genfit::KalmanFitterInfo *>(
                tp->getFitterInfo(rep))
                ->getBackwardUpdate();

        if (nullptr == state)
        {
            GenfitMsg::Get() << MSG::DEBUG << "In ExtrapolateToPoint KalmanFittedStateOnPlane is null" << endmsg;
            return trackLength * unit::cm;
        }
        trackLength = rep->extrapolateToPoint(*state,
                                              point * (1 / unit::cm), stopAtBoundary, calcJacobianNoise);
        rep->getPosMom(*state, pos, mom); // FIXME exception exist
        pos = pos * unit::cm;
        mom = mom * unit::GeV;
    }
    catch (genfit::Exception &e)
    {
        GenfitMsg::Get() << MSG::ERROR
                         << "Exception in GenfitFitter::ExtrapolateToPoint"
                         << e.what() << endmsg;
        trackLength = 1e9 * unit::cm;
    }
    return trackLength * unit::cm;
} // end of ExtrapolateToPoint

GenfitFitter &GenfitFitter::operator=(
    const GenfitFitter &r)
{
    fFitterType = r.fFitterType;
    fMinIterations = r.fMinIterations;
    fMaxIterations = r.fMaxIterations;
    fDeltaPval = r.fDeltaPval;
    fRelChi2Change = r.fRelChi2Change;
    fBlowUpFactor = r.fBlowUpFactor;
    fResetOffDiagonals = r.fResetOffDiagonals;
    fBlowUpMaxVal = r.fBlowUpMaxVal;
    fMultipleMeasurementHandling = r.fMultipleMeasurementHandling;
    fMaxFailedHits = r.fMaxFailedHits;
    fAnnealingNSteps = r.fAnnealingNSteps;
    fDeltaWeight = r.fDeltaWeight;
    fAnnealingBetaStart = r.fAnnealingBetaStart;
    fAnnealingBetaStop = r.fAnnealingBetaStop;
    fNoEffects = r.fNoEffects;
    fEnergyLossBetheBloch = r.fEnergyLossBetheBloch;
    fNoiseBetheBloch = r.fNoiseBetheBloch;
    fNoiseCoulomb = r.fNoiseCoulomb;
    fEnergyLossBrems = r.fEnergyLossBrems;
    fNoiseBrems = r.fNoiseBrems;
    fIgnoreBoundariesBetweenEqualMaterials = r.fIgnoreBoundariesBetweenEqualMaterials;
    fMscModelName = r.fMscModelName;
    fDebug = r.fDebug;
    fHist = r.fHist;
    return *this;
}

void GenfitFitter::Print(const char *name)
{
    if (fDebug <= 0)
    {
        return;
    }

    if (0 == strlen(name))
        name = fName.c_str();
    // TODO print all fitting parameters
    GenfitMsg::Get() << MSG::DEBUG << name << " GenfitFitter Global Parameters:" << endmsg;
    GenfitMsg::Get() << MSG::DEBUG << name << " Fitter type          = " << fFitterType << endmsg;
    GenfitMsg::Get() << MSG::DEBUG << name << " Fitting Parameters:" << endmsg;
    GenfitMsg::Get() << MSG::DEBUG << name << " MinIteration         = " << fMinIterations << endmsg;
    GenfitMsg::Get() << MSG::DEBUG << name << " MaxIteration         = " << fMaxIterations << endmsg;
    GenfitMsg::Get() << MSG::DEBUG << name << " fDeltaPval           = " << fDeltaPval << endmsg;
    GenfitMsg::Get() << MSG::DEBUG << name << " Material Effect Parameters:" << endmsg;
    GenfitMsg::Get() << MSG::DEBUG << name << " fNoEffects           = " << fNoEffects << endmsg;
    GenfitMsg::Get() << MSG::DEBUG << name << " fEnergyLossBetheBloch= " << fEnergyLossBetheBloch << endmsg;
    GenfitMsg::Get() << MSG::DEBUG << name << " fNoiseBetheBloch     = " << fNoiseBetheBloch << endmsg;
    GenfitMsg::Get() << MSG::DEBUG << name << " fNoiseCoulomb        = " << fNoiseCoulomb << endmsg;
    GenfitMsg::Get() << MSG::DEBUG << name << " fEnergyLossBrems     = " << fEnergyLossBrems << endmsg;
    GenfitMsg::Get() << MSG::DEBUG << name << " fNoiseBrems          = " << fNoiseBrems << endmsg;
    GenfitMsg::Get() << MSG::DEBUG << name << " fIgnoreBoundariesBetweenEqualMaterials= " << fIgnoreBoundariesBetweenEqualMaterials << endmsg;
    GenfitMsg::Get() << MSG::DEBUG << name << " fMscModelName        = " << fMscModelName << endmsg;
    GenfitMsg::Get() << MSG::DEBUG << name << " fDebug               = " << fDebug << endmsg;
    GenfitMsg::Get() << MSG::DEBUG << name << " fHist                 = " << fHist << endmsg;

    if (fFitterType == "DAF" || fFitterType == "DAFRef")
    {
        genfit::DAF *daf = GetDAF();

        if (nullptr != daf)
        {
            std::ostringstream sBetas;
            std::vector<double> betas = daf->getBetas();
            for (unsigned int i = 0; i < betas.size(); ++i)
            {
                sBetas << betas.at(i) << ",";
            }
            GenfitMsg::Get() << MSG::DEBUG << " print " << betas.size() << " betas: %s " << sBetas.str() << endmsg;
            GenfitMsg::Get() << MSG::DEBUG << fName << " fDeltaWeight         = " << fDeltaWeight << endmsg;
            GenfitMsg::Get() << MSG::DEBUG << " DAF maxIterations= " << daf->getMaxIterations() << endmsg;
            GenfitMsg::Get() << MSG::DEBUG << " DAF minIterations= " << daf->getMinIterations() << endmsg;
            GenfitMsg::Get() << MSG::DEBUG << " DAF deltaPval= " << daf->getDeltaPval() << endmsg;
        }
    }
    genfit::KalmanFitterRefTrack *ref = GetKalRef();
    if (nullptr != ref)
    {
        std::ostringstream sBetas;
        GenfitMsg::Get() << MSG::DEBUG << " DAF maxIterations= " << ref->getMaxIterations() << endmsg;
        GenfitMsg::Get() << MSG::DEBUG << " DAF minIterations= " << ref->getMinIterations() << endmsg;
        GenfitMsg::Get() << MSG::DEBUG << " DAF deltaPval= " << ref->getDeltaPval() << endmsg;
    }
}

/// Setters of AbsKalmanFitter
void GenfitFitter::SetMinIterations(unsigned int val)
{
    fAbsKalman->setMinIterations(val);
    fMinIterations = val;
}

void GenfitFitter::SetMaxIterations(unsigned int maxIterations, double bStart, double bFinal)
{
    if (maxIterations <= 4)
    {
        GenfitMsg::Get() << MSG::ERROR << "Could NOT set MaxIteration<=4!" << endmsg;
        throw std::runtime_error("GenfitFitter::SetMaxIterations: maxIterations <= 4");
        return;
    }
    fAbsKalman->setMaxIterations(maxIterations);
    fMaxIterations = maxIterations;
    GenfitMsg::Get() << MSG::DEBUG << " MaxIteration " << maxIterations << endmsg;

    // set bStart and bFinal for DAF
    if (fFitterType == "DAF" || fFitterType == "DAFRef")
    {
        GenfitMsg::Get() << MSG::DEBUG << "bStart " << bStart << " bFinal " << bFinal << endmsg;
        // for genfit version less than 2.2.0
        genfit::DAF *daf = dynamic_cast<genfit::DAF *>(fAbsKalman);
        daf->setAnnealingScheme(bStart, bFinal, maxIterations);
    }
    return;
}
void GenfitFitter::SetDeltaPval(double val)
{
    fAbsKalman->setDeltaPval(val);
    fDeltaPval = val;
}
void GenfitFitter::SetRelChi2Change(double val)
{
    fAbsKalman->setRelChi2Change(val);
    fRelChi2Change = val;
}
void GenfitFitter::SetBlowUpFactor(double val)
{
    fAbsKalman->setBlowUpFactor(val);
    fBlowUpFactor = val;
}
void GenfitFitter::SetResetOffDiagonals(bool val)
{
    fAbsKalman->setResetOffDiagonals(val);
    fResetOffDiagonals = val;
}
void GenfitFitter::SetBlowUpMaxVal(double val)
{
    fAbsKalman->setBlowUpMaxVal(val);
    fBlowUpMaxVal = val;
}
void GenfitFitter::SetMultipleMeasurementHandling(
    genfit::eMultipleMeasurementHandling val)
{
    fAbsKalman->setMultipleMeasurementHandling(val);
    fMultipleMeasurementHandling = val;
}
void GenfitFitter::SetMaxFailedHits(int val)
{
    fAbsKalman->setMaxFailedHits(val);
    fMaxFailedHits = val;
}
/// DAF setters
void GenfitFitter::SetConvergenceDeltaWeight(double val)
{
    genfit::DAF *daf = GetDAF();
    if (nullptr != daf)
        daf->setConvergenceDeltaWeight(val);
    fDeltaWeight = val;
}
void GenfitFitter::SetAnnealingScheme(
    double bStart, double bFinal, unsigned int nSteps)
{
    genfit::DAF *daf = GetDAF();
    if (nullptr != daf)
        daf->setAnnealingScheme(bStart, bFinal, nSteps);
    fAnnealingBetaStart = bStart;
    fAnnealingBetaStop = bFinal;
    fAnnealingNSteps = nSteps;
}
// TODO chi2Cuts?
/// Material effects
void GenfitFitter::SetNoEffects(bool val)
{
    genfit::MaterialEffects::getInstance()->setNoEffects();
    fNoEffects = val;
}
void GenfitFitter::SetEnergyLossBetheBloch(bool val)
{
    genfit::MaterialEffects::getInstance()->setEnergyLossBetheBloch(val);
    fEnergyLossBetheBloch = val;
}
void GenfitFitter::SetNoiseBetheBloch(bool val)
{
    genfit::MaterialEffects::getInstance()->setNoiseBetheBloch(val);
    fNoiseBetheBloch = val;
}
void GenfitFitter::SetNoiseCoulomb(bool val)
{
    genfit::MaterialEffects::getInstance()->setNoiseCoulomb(val);
    fNoiseCoulomb = val;
}
void GenfitFitter::SetEnergyLossBrems(bool val)
{
    genfit::MaterialEffects::getInstance()->setEnergyLossBrems(val);
    fEnergyLossBrems = val;
}
void GenfitFitter::SetNoiseBrems(bool val)
{
    genfit::MaterialEffects::getInstance()->setNoiseBrems(val);
    fNoiseBrems = val;
}
void GenfitFitter::SetIgnoreBoundariesBetweenEqualMaterials(bool val)
{
    genfit::MaterialEffects::getInstance()->ignoreBoundariesBetweenEqualMaterials(val);
    fIgnoreBoundariesBetweenEqualMaterials = val;
}
void GenfitFitter::SetMscModelName(std::string val)
{
    genfit::MaterialEffects::getInstance()->setMscModel(val);
    fMscModelName = val;
}
void GenfitFitter::SetMaterialDebugLvl(unsigned int val)
{
    genfit::MaterialEffects::getInstance()->setDebugLvl(val);
}
/// Set GenfitFitter parameters
void GenfitFitter::SetDebug(unsigned int val)
{
    GenfitMsg::Get() << MSG::DEBUG << "set fitter debugLvl " << val << endmsg;
    if (val > 10){
        genfit::MaterialEffects::getInstance()->setDebugLvl(val);
    }
    fDebug = val;
}
void GenfitFitter::SetHist(unsigned int val) { fHist = val; }

genfit::DAF *GenfitFitter::GetDAF()
{
    genfit::DAF *daf = nullptr;
    try
    {
        daf = dynamic_cast<genfit::DAF *>(fAbsKalman);
    }
    catch (...)
    {
        GenfitMsg::Get() << MSG::ERROR << "dynamic_cast from AbsFitter to DAF failed!" << endmsg;
        return nullptr;
    }
    return daf;
}

genfit::KalmanFitterRefTrack *GenfitFitter::GetKalRef()
{
    genfit::KalmanFitterRefTrack *ref = nullptr;
    try
    {
        ref = dynamic_cast<genfit::KalmanFitterRefTrack *>(fAbsKalman);
    }
    catch (...)
    {
        GenfitMsg::Get() << MSG::ERROR
                         << "dynamic_cast from AbsFitter to KalmanFitterRefTrack failed!" << endmsg;
    }
    return ref;
}

void GenfitFitter::InitHist(std::string name)
{
    if (0 == name.length())
        return;
    GenfitMsg::Get() << MSG::DEBUG << "GenfitFitter::InitHist " << name << endmsg;
    // GetDAF()->initHist(name);
}

void GenfitFitter::WriteHist()
{
    GenfitMsg::Get() << MSG::DEBUG << "GenfitFitter::WriteHist " << endmsg;
    // GetDAF()->writeHist();
}
