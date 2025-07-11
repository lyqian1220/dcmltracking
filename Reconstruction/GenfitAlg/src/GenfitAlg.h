/////////////////////////////////////////////////////////////////
//
// This is an algorithm for track fitting for BESIII rec. track
// with genfit.
//
// In this file, including:
//   an algorithm for track fitting wit genfit
//
//   Units are following HEPUnits
//
// Authors:
//   Zhang Yao (zhangyao@ihep.ac.cn)
//
/////////////////////////////////////////////////////////////////

#pragma once
#include "GaudiKernel/Algorithm.h"
#include "GaudiKernel/NTuple.h"
#include "time.h"
#include <string>

class IBesMagFieldSvc;
class IMdcGeomSvc;
class IRawDataProviderSvc;
class GenfitTrack;
class GenfitFitter;
class RecMdcTrack;
class Helix;


class GenfitAlg : public Algorithm
{
public:
    GenfitAlg(const std::string &name, ISvcLocator *pSvcLocator);
    StatusCode initialize();
    StatusCode execute();
    StatusCode finalize();

private:
    void debugTrack(int iPdg, const GenfitTrack *gfTk, const RecMdcTrack *recTk, Helix &pocaHelix);
    void debugEvent();
    void debugDoca(RecMdcTrack *recMdcTrack, const GenfitTrack *genfitTrack);
    void debugTruthHit();
    StatusCode initializeMdcGeomSvc();

    bool isMdcGeomSvcNotInit{true};

    /// Get the fitted state of the track on the POCA
    bool GetFittedStatePOCA(Helix &helix, GenfitTrack *genfitTrack, int repID, bool biased = true) const;

    // control parameters set by run time properties
    int m_debug;
    std::string m_fitterType;     // default DAFRef, DAFRef, DAF
    bool m_correctBremsstrahlung; // default false, do not correct bremsstrahlung
    bool m_noMaterialEffects;     // default false, correct material effects
    int m_maxIteration;           // default 20
    bool m_resortHits;            // default true
    double m_bStart;
    double m_bFinal;
    double m_mdcCornerCuts;
    double m_hitNearWireCut;
    int m_evtSelection;
    int m_ndfCut;     // default true
    double m_chi2Cut; // default 100
    int m_fitSuccess[5];
    int m_nMdcTrack;
    int m_debugPid;
    bool m_useTruthSeed;
    bool m_useRecLRAmbig;
    std::string m_genfitHistRootName;
    std::string m_genfitGeom;

    bool m_useTruthHit;
    bool m_showDisplay;
    double m_initCovResPos;
    double m_initCovResMom;

    // Constants
    static const unsigned int NPID; // 5:e,mu,pi,K,proton

    double m_truthDrift[43][288];
    double m_truthPos[43][288][3];
    int m_truthLr[43][288];
    int m_truthTkId[43][288];
    GenfitFitter *m_genfitFitter;
    IRawDataProviderSvc *m_rawDataProviderSvc;
    IMdcGeomSvc *mdcGeomSvc;
    // IBesMagFieldSvc *m_besMagFieldSvc;

    /// tuples
    NTuple::Tuple *m_tuple;
    NTuple::Item<int> m_run;
    NTuple::Item<int> m_evt;
    NTuple::Item<int> m_tkId;
    NTuple::Item<int> m_mcIndex;         // number of navigated MC particle
    NTuple::Matrix<double> m_pocaPosMc;  // 2 dim matched particle and 3 pos.
    NTuple::Matrix<double> m_pocaMomMc;  // 2 dim matched particle and 3 mom.
    NTuple::Array<double> m_pocaMomMcP;  // 2 dim matched particle and p
    NTuple::Array<double> m_pocaMomMcPt; // 2 dim matched particle and pt
    NTuple::Array<double> m_pocaPosMdc;  // pos 0:x,1:y,2:z
    NTuple::Array<double> m_pocaMomMdc;  // mom. 0:px,1:py,2:pz
    NTuple::Item<int> m_pidIndex;
    NTuple::Matrix<double> m_firstPosKal;  // 5 particle hypothesis and pos. at first
    NTuple::Array<double> m_firstMomKalP;  // 5 particle hypothesis and mom. at first
    NTuple::Array<double> m_firstMomKalPt; // 5 particle hypothesis and mom. at first
    NTuple::Matrix<double> m_pocaPosKal;   // 5 particle hypothesis and 3 mom.
    NTuple::Matrix<double> m_pocaMomKal;   // 5 particle hypothesis and 3 mom.
    NTuple::Array<double> m_pocaMomKalP;   // 5 particle hypothesis and p
    NTuple::Array<double> m_pocaMomKalPt;  // 5 particle hypothesis and pt
    NTuple::Array<int> m_nDofKal;
    NTuple::Array<double> m_chi2Kal;
    NTuple::Array<bool> m_convergeKal;
    NTuple::Array<bool> m_isFittedKal;
    NTuple::Item<int> m_nDigi;
    NTuple::Item<int> m_nHitMc;
    NTuple::Item<int> m_nHitMdc;
    NTuple::Item<int> m_nClusterCgem;
    NTuple::Item<int> m_nHitKalInput;
    NTuple::Array<double> m_mdcHitDriftT;
    NTuple::Array<double> m_mdcHitDriftDl;
    NTuple::Array<double> m_mdcHitDriftDr;
    NTuple::Array<int> m_mdcHitLr;
    NTuple::Array<int> m_mdcHitLayer;
    NTuple::Array<int> m_mdcHitWire;
    NTuple::Array<double> m_mdcHitExpDoca;
    NTuple::Array<double> m_mdcHitExpMcDoca;
    NTuple::Array<double> m_mdcHitErr;
    NTuple::Array<int> m_nHitFailedKal;
    NTuple::Array<int> m_nHitFitted;
    NTuple::Array<double> m_time;
    // truth
    NTuple::Array<int> m_mdcHitMcLr;
    NTuple::Array<int> m_mdcHitMcTkId;
    NTuple::Array<double> m_mdcHitMcDrift;
    NTuple::Array<double> m_mdcHitMcX;
    NTuple::Array<double> m_mdcHitMcY;
    NTuple::Array<double> m_mdcHitMcZ;
    NTuple::Array<double> m_mdcHitExpMcPocaX;
    NTuple::Array<double> m_mdcHitExpMcPocaY;
    NTuple::Array<double> m_mdcHitExpMcPocaZ;
    NTuple::Array<double> m_mdcHitExpMcPocaWireX;
    NTuple::Array<double> m_mdcHitExpMcPocaWireY;
    NTuple::Array<double> m_mdcHitExpMcPocaWireZ;

    //   // init event display
    //   genfit::EventDisplay *m_display;

    // Timer
    clock_t m_timer;
};
