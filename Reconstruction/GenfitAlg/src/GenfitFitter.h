/////////////////////////////////////////////////////////////////
//
// This is an interface of to call genfit fitter
//
// In this file, including:
//   a genfit fitter class
//   Fitter type is fixed after creation
//   Magnetic field and geometry for material effect are singletons in genfit.
//   They will be set before fitting and before each time call track rep.
//
// Authors:
//   Zhang Yao (zhangyao@ihep.ac.cn)
//   Yuki Fuji (yfujii@ihep.ac.cn)
//   Yohei Nakatsugawa (yohei@ihep.ac.cn)
//
/////////////////////////////////////////////////////////////////

#ifndef GENFITFITTER_H
#define GENFITFITTER_H


#include "AbsKalmanFitter.h"

#include <TGeoManager.h>
#include <TVector3.h>

#include <string>

class GenfitTrack;
class GenfitField;
namespace genfit{
  class FieldManager;
  class DAF;
  class AbsKalmanFitter;
  class KalmanFitterRefTrack;
}

/// The GenfitTrack class
class GenfitFitter{
  private:
    GenfitFitter(const GenfitFitter&){};
    GenfitFitter& operator=(const GenfitFitter&);

  public:
    /// Type of fitter are : DAFRef, DAF, KalmanFitter, KalmanFitterRefTrack
    GenfitFitter(std::string type="DAFRef",std::string geom=nullptr, std::string name="GenfitFitter");
    ~GenfitFitter();

    /// Magnetic field and geometry for material effect in genfit
    /// is singleton, please SET before use !!!!
    void SetField();

    /// is singleton, please SET before use !!!!
    void SetGeoMaterial(std::string geom=nullptr);

    /// Main fitting function
    int ProcessTrack(GenfitTrack* track, bool resort);

    /// fitting with rep
    int ProcessTrackWithRep(GenfitTrack* track,int repID,bool resort);

    /// Extrapolate the track to the CDC hit
    /// Output: poca pos and dir and poca distance to the hit wire
    /// Input: genfit track, pos and mom, two ends of a wire
    ///        pos, and mom are position & momentum at starting point
    double ExtrapolateToHit(TVector3& poca, TVector3& pocaDir,
        TVector3& pocaOnWire, double& doca, const GenfitTrack* track,
        TVector3 pos, TVector3 mom, TVector3 end0, TVector3 end1, int debug=0,
        int repID=0, bool stopAtBoundary=false, bool calcJacobianNoise=false);

    /// Extrapolate the track to the cylinder at fixed radius
    /// Output: pos and mom at fixed radius
    /// Input: genfitTrack, radius of cylinder at center of the origin,
    ///        repID, stopAtBoundary and calcAverageState
    double ExtrapolateToCylinder(TVector3& pos, TVector3& mom,
        GenfitTrack* track, double radius, const TVector3 linePoint,
        const TVector3 lineDirection, int hitID =0, int repID=0,
        bool stopAtBoundary=false, bool calcJacobianNoise=false);

    /// Extrapolate the track to the point
    /// Output: pos and mom of POCA point to point
    /// Input: genfitTrack, point, repID, stopAtBoundary and calcAverageState
    /// In BESIII, repID same with pidType
    double ExtrapolateToPoint(TVector3& pos, TVector3& mom,
        const GenfitTrack* genfitTrack, const TVector3& point, int repID=0,
        bool stopAtBoundary = false, bool calcJacobianNoise = false) const;

    /// Setters
    void SetFitterType(const char* val);
    void SetMinIterations(unsigned int val);
    void SetMaxIterations(unsigned int maxIterations, double bStart = -999.,double bFinal = -999.);
    void SetDeltaPval(double val);
    void SetRelChi2Change(double val);
    void SetBlowUpFactor(double val);
    void SetResetOffDiagonals(bool val);
    void SetBlowUpMaxVal(double val);
    void SetMultipleMeasurementHandling(genfit::eMultipleMeasurementHandling val);
    void SetMaxFailedHits(int val);
    void SetConvergenceDeltaWeight(double val);
    void SetAnnealingScheme(double bStart, double bFinal, unsigned int nSteps);
    //TODO chi2cut?
    void SetNoEffects(bool val);
    void SetEnergyLossBetheBloch(bool val);
    void SetNoiseBetheBloch(bool val);
    void SetNoiseCoulomb(bool val);
    void SetEnergyLossBrems(bool val);
    void SetNoiseBrems(bool val);
    void SetIgnoreBoundariesBetweenEqualMaterials(bool val);
    void SetMscModelName(std::string val);
    void SetMaterialDebugLvl(unsigned int val);
    void SetDebug(unsigned int val);
    void SetHist(unsigned int val);

    /// Getters
    std::string GetFitterType() const {return fFitterType;}
    unsigned int GetMinIterations() const { return fMinIterations; }
    unsigned int GetMaxIterations() const { return fMaxIterations; }
    double GetDeltaPval() const { return fDeltaPval; }
    double GetRelChi2Change() const { return fRelChi2Change; }
    double GetBlowUpFactor() const { return fBlowUpFactor; }
    double GetBlowUpMaxVal() const { return fBlowUpMaxVal; }
    bool GetResetOffDiagonals() const { return fResetOffDiagonals; }
    genfit::eMultipleMeasurementHandling GetMultipleMeasurementHandling()
      const { return fMultipleMeasurementHandling; }
    int GetMaxFailedHits() const { return fMaxFailedHits; }
    double GetConvergenceDeltaWeight() const { return fDeltaWeight; }
    float GetAnnealingBetaStart() const {return fAnnealingBetaStart;}
    float GetAnnealingBetaStop() const {return fAnnealingBetaStop;}
    bool GetNoEffects(){return fNoEffects;}
    bool GetEnergyLossBetheBloch(){return fEnergyLossBetheBloch;}
    bool GetNoiseBetheBloch(){return fNoiseBetheBloch;}
    bool GetNoiseCoulomb(){return fNoiseCoulomb;}
    bool GetEnergyLossBrems(){return fEnergyLossBrems;}
    bool GetNoiseBrems(){return fNoiseBrems;}
    bool GetIgnoreBoundariesBetweenEqualMaterials()
    {return fIgnoreBoundariesBetweenEqualMaterials;}
    std::string GetMscModelName(){return fMscModelName;}
    int  GetDebug() const {return fDebug;}
    int  GetHist() const {return fHist;}

    /// Printer
    void Print(const char* name="");
    void InitHist(std::string name);
    void WriteHist();

    std::string GetName(void) const {return fName;}

  private:

    /// Initialize fitter and setting fitter parameter
    int Init();

    /// get DAF fitter
    genfit::DAF* GetDAF();
    genfit::KalmanFitterRefTrack* GetKalRef();

    genfit::AbsKalmanFitter* fAbsKalman;/// kalman fitter object
    TGeoManager* fGeoManager;/// kalman fitter object
    GenfitField* fGenfitField;/// field
    genfit::FieldManager* fFieldManager;/// field

    ///     0, geometry same with which from IOADatabase
    ///     1, user defined geometry
    //int          geomTypeForMaterialEffect;?

    /// fitting method: DAFRef,DAF,KalmanFitter,KalmanFitterRefTrack
    std::string fFitterType;

    std::string fName;

    /// control parameters for fitter
    unsigned int fMinIterations;     /// minimum number of iterations
    unsigned int fMaxIterations;     /// maximum number of iterations
    double       fDeltaPval;         /// delta pVal that converged in genfit
    double       fRelChi2Change;     ///
    double       fBlowUpFactor;      ///
    bool         fResetOffDiagonals; ///
    double       fBlowUpMaxVal;      ///
    genfit::eMultipleMeasurementHandling fMultipleMeasurementHandling;///
    int          fMaxFailedHits;     ///
    double       fDeltaWeight;       /// delta weight that converged in genfit
    double       fAnnealingBetaStart;/// start beta for annealing
    double       fAnnealingBetaStop; /// stop beta for annealing
    unsigned int fAnnealingNSteps;   /// n steps

    /// control parameters for material effects
    bool         fNoEffects;
    bool         fEnergyLossBetheBloch;
    bool         fNoiseBetheBloch;
    bool         fNoiseCoulomb;
    bool         fEnergyLossBrems;
    bool         fNoiseBrems;
    bool         fIgnoreBoundariesBetweenEqualMaterials;
    std::string  fMscModelName;

    int          fDebug;             /// debug
    int          fHist;             /// hist
};

#endif
