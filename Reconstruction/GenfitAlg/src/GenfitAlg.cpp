#include "GenfitAlg.h"
#include "EventModel/EventHeader.h"
#include "EventNavigator/EventNavigator.h"
#include "EvTimeEvent/RecEsTime.h"
#include "GaudiKernel/IDataManagerSvc.h"
#include "GaudiKernel/MsgStream.h"
#include "GaudiKernel/SmartDataPtr.h"
#include "GenfitTrack.h"
#include "GenfitFitter.h"
#include "HEPUnits.h"
#include "Identifier/Identifier.h"
#include "Identifier/MdcID.h"
#include "MdcCalibFunSvc/IMdcCalibFunSvc.h"
#include "MdcGeomSvc/IMdcGeomSvc.h"
#include "MdcTrackHelper/MdcTrackHelper.h"
#include "ReconEvent/ReconEvent.h"
#include "McTruth/McParticle.h"
#include "MdcRawEvent/MdcDigi.h"
#include "MdcRecEvent/RecMdcHit.h"
#include "MdcRecEvent/RecMdcTrack.h"
#include "MdcRecEvent/RecMdcKalTrack.h"
#include "MdcRecEvent/RecMdcKalHelixSeg.h"
#include "RawDataProviderSvc/IRawDataProviderSvc.h"
#include "TrackUtil/Helix.h"
#ifdef CGEM
#include "CgemGeomSvc/ICgemGeomSvc.h"
#include "CgemRecEvent/RecCgemCluster.h"
#endif

#include "CLHEP/Geometry/Point3D.h"
#include "TLorentzVector.h"
#include <cstdlib>

#ifndef ENABLE_BACKWARDS_COMPATIBILITY
//  backwards compatibility will be enabled ONLY in CLHEP 1.9
typedef HepGeom::Point3D<double> HepPoint3D;
#endif

const unsigned int GenfitAlg::NPID = 5; // 5:e,mu,pi,K,proton

DECLARE_COMPONENT(GenfitAlg)
GenfitAlg::GenfitAlg(const std::string &name, ISvcLocator *pSvcLocator) : Algorithm(name, pSvcLocator)
{
    declareProperty("debug", m_debug = 0);
    declareProperty("fitterType", m_fitterType = "DAFRef"); // DAF,DAFRef,KalmanFitter,KalmanFitterRefTrack
    declareProperty("correctBremsstrahlung", m_correctBremsstrahlung = false);
    declareProperty("noMaterialEffects", m_noMaterialEffects = false);
    declareProperty("maxIteration", m_maxIteration = 20);
    declareProperty("resortHits", m_resortHits = true);
    declareProperty("ndfCut", m_ndfCut = 1);
    declareProperty("bStart", m_bStart = 100);
    declareProperty("bFinal", m_bFinal = 0.01);
    declareProperty("mdcCornerCuts", m_mdcCornerCuts = -999); // mdc corner cuts, negative for no cut
    declareProperty("hitNearWireCut", m_hitNearWireCut = -999);
    declareProperty("evtSelection", m_evtSelection = -999);
    declareProperty("useTruthSeed", m_useTruthSeed = false);
    declareProperty("useRecLRAmbig", m_useRecLRAmbig = true);
    declareProperty("genfitHistRootName", m_genfitHistRootName = "");
    declareProperty("useTruthHit", m_useTruthHit = false);
    declareProperty("genfitGeom", m_genfitGeom = "");
    declareProperty("showDisplay", m_showDisplay = false);
    declareProperty("initCovResPos", m_initCovResPos = 1);
    declareProperty("initCovResMom", m_initCovResMom = 0.1);
    declareProperty("chi2Cut", m_chi2Cut = 100);
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * *

StatusCode GenfitAlg::initialize()
{
    MsgStream log(msgSvc(), name());
    log << MSG::INFO << " GenfitAlg initialize()" << endmsg;

    /// New a genfit fitter
    m_genfitFitter = new GenfitFitter(m_fitterType, m_genfitGeom);

    /// set parameters
    m_genfitFitter->SetEnergyLossBrems(m_correctBremsstrahlung);
    m_genfitFitter->SetNoiseBrems(m_correctBremsstrahlung);
    m_genfitFitter->SetDebug(m_debug);
    m_genfitFitter->SetNoEffects(m_noMaterialEffects || (-1 == m_debugPid));
    m_genfitFitter->SetMaxIterations(m_maxIteration, m_bStart, m_bFinal);

    // print genfit parameters
    m_genfitFitter->Print();

    // Initialize histogram
    m_genfitFitter->InitHist(m_genfitHistRootName);

    // Initialize member variables
    for (int i = 0; i < 5; i++)
    {
        m_fitSuccess[i] = 0;
    }
    m_nMdcTrack = 0;

    // Initialize RawDataProviderSvc
    StatusCode sc = service("RawDataProviderSvc", m_rawDataProviderSvc);
    if (sc.isFailure())
    {
        log << MSG::FATAL << "Could not load RawDataProviderSvc!" << endmsg;
        return StatusCode::FAILURE;
    }

    // book tuple
    NTuplePtr nt(ntupleSvc(), "genfit");
    if (nt)
    {
        m_tuple = nt;
    }
    else
    {
        m_tuple = ntupleSvc()->book("genfit", CLID_ColumnWiseTuple, "GenfitAlg");
        if (m_tuple)
        {
            sc = m_tuple->addItem("run", m_run);
            sc = m_tuple->addItem("evt", m_evt);
            sc = m_tuple->addItem("tkId", m_tkId);
            sc = m_tuple->addItem("mcIndex", m_mcIndex, 0, 20); // maximum 20 mcParticles
            sc = m_tuple->addItem("truthPocaMc", m_mcIndex, m_pocaPosMc, 3);
            sc = m_tuple->addItem("pocaPosMc", m_mcIndex, m_pocaPosMc, 3);
            sc = m_tuple->addItem("pocaMomMc", m_mcIndex, m_pocaMomMc, 3);
            sc = m_tuple->addItem("pocaMomMcP", m_mcIndex, m_pocaMomMcP);
            sc = m_tuple->addItem("pocaMomMcPt", m_mcIndex, m_pocaMomMcPt);
            sc = m_tuple->addItem("pocaPosMdc", 3, m_pocaPosMdc);
            sc = m_tuple->addItem("pocaMomMdc", 3, m_pocaMomMdc);
            sc = m_tuple->addItem("index", m_pidIndex, 0, 5);
            sc = m_tuple->addItem("firstPosKalP", 5, 3, m_firstPosKal);
            sc = m_tuple->addItem("firstMomKalP", 5, m_firstMomKalP);
            sc = m_tuple->addItem("firstMomKalPt", 5, m_firstMomKalPt);
            sc = m_tuple->addItem("pocaPosKal", 5, 3, m_pocaPosKal);
            sc = m_tuple->addItem("pocaMomKal", 5, 3, m_pocaMomKal);
            sc = m_tuple->addItem("pocaMomKalP", 5, m_pocaMomKalP);
            sc = m_tuple->addItem("pocaMomKalPt", 5, m_pocaMomKalPt);
            sc = m_tuple->addItem("nDofKal", m_pidIndex, m_nDofKal);
            sc = m_tuple->addItem("chi2Kal", m_pidIndex, m_chi2Kal);
            sc = m_tuple->addItem("convergeKal", m_pidIndex, m_convergeKal);
            sc = m_tuple->addItem("isFittedKal", m_pidIndex, m_isFittedKal);
            sc = m_tuple->addItem("nHitFailedKal", m_pidIndex, m_nHitFailedKal);
            sc = m_tuple->addItem("nHitFitted", m_pidIndex, m_nHitFitted);
            sc = m_tuple->addItem("nDigi", m_nDigi);
            sc = m_tuple->addItem("nHitMc", m_nHitMc);
            sc = m_tuple->addItem("nHitKalInput", m_nHitKalInput);
            sc = m_tuple->addItem("nClusterCgem", m_nClusterCgem);
            sc = m_tuple->addItem("nHitMdc", m_nHitMdc, 0, 6796);
            sc = m_tuple->addItem("mdcHitDriftT", m_nHitMdc, m_mdcHitDriftT);
            sc = m_tuple->addItem("mdcHitDriftDl", m_nHitMdc, m_mdcHitDriftDl);
            sc = m_tuple->addItem("mdcHitDriftDr", m_nHitMdc, m_mdcHitDriftDr);
            sc = m_tuple->addItem("mdcHitLr", m_nHitMdc, m_mdcHitLr);
            sc = m_tuple->addItem("mdcHitLayer", m_nHitMdc, m_mdcHitLayer);
            sc = m_tuple->addItem("mdcHitWire", m_nHitMdc, m_mdcHitWire);
            sc = m_tuple->addItem("mdcHitExpDoca", m_nHitMdc, m_mdcHitExpDoca);
            sc = m_tuple->addItem("mdcHitExpMcDoca", m_nHitMdc, m_mdcHitExpMcDoca);
            sc = m_tuple->addItem("mdcHitErr", m_nHitMdc, m_mdcHitErr);
            sc = m_tuple->addItem("mdcHitMcTkId", m_nHitMdc, m_mdcHitMcTkId);
            sc = m_tuple->addItem("mdcHitMcLr", m_nHitMdc, m_mdcHitMcLr);
            sc = m_tuple->addItem("mdcHitMcDrift", m_nHitMdc, m_mdcHitMcDrift);
            sc = m_tuple->addItem("mdcHitMcX", m_nHitMdc, m_mdcHitMcX);
            sc = m_tuple->addItem("mdcHitMcY", m_nHitMdc, m_mdcHitMcY);
            sc = m_tuple->addItem("mdcHitMcZ", m_nHitMdc, m_mdcHitMcZ);
            sc = m_tuple->addItem("mcPocaX", m_nHitMdc, m_mdcHitExpMcPocaX);
            sc = m_tuple->addItem("mcPocaY", m_nHitMdc, m_mdcHitExpMcPocaY);
            sc = m_tuple->addItem("mcPocaZ", m_nHitMdc, m_mdcHitExpMcPocaZ);
            sc = m_tuple->addItem("mcPocaWireX", m_nHitMdc, m_mdcHitExpMcPocaWireX);
            sc = m_tuple->addItem("mcPocaWireY", m_nHitMdc, m_mdcHitExpMcPocaWireY);
            sc = m_tuple->addItem("mcPocaWireZ", m_nHitMdc, m_mdcHitExpMcPocaWireZ);
            sc = m_tuple->addItem("time", m_pidIndex, m_time);
            log << MSG::DEBUG << "Book tuple GenfitAlg/genfit" << endmsg;
        }
        else
        {
            log << MSG::ERROR << "Cannot book tuple GenfitAlg/genfit" << endmsg;
        }
    } // end of book tuple

    // init genfit event display
    // if (m_showDisplay) m_display = genfit::EventDisplay::getInstance();
    return StatusCode::SUCCESS;
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * *

StatusCode GenfitAlg::execute()
{
    m_timer = clock();
    MsgStream log(msgSvc(), name());
    log << MSG::INFO << " GenfitAlg in execute()" << endmsg;
    StatusCode sc;

    /// Initialize MdcGeomSvc if not already done
    if (isMdcGeomSvcNotInit && initializeMdcGeomSvc() != StatusCode::SUCCESS)
    {
        return StatusCode::FAILURE;
    }

    /// Retrieve EventHeader
    SmartDataPtr<Event::EventHeader> eventHeader(eventSvc(), "/Event/EventHeader");
    if (!eventHeader)
    {
        log << MSG::INFO << "Could not retrieve event header" << endmsg;
        return StatusCode::SUCCESS;
    }

    if (m_debug)
    {
        std::cout << " run " << eventHeader->runNumber() << " evt " << eventHeader->eventNumber() << std::endl;
    }

    /// retrieve RecMdcTrackCol
    SmartDataPtr<RecMdcTrackCol> recMdcTrackCol(eventSvc(), "/Event/Recon/RecMdcTrackCol");
    if (!recMdcTrackCol || recMdcTrackCol->size() <= 0)
    {
        log << MSG::INFO << "Could not find RecMdcTrackCol" << endmsg;
        return StatusCode::SUCCESS;
    }

    /// Clear RecMdcKalTrackCol
    SmartIF<IDataManagerSvc> dataManSvc(eventSvc());
    DataObject *dataObject = nullptr;
    sc = eventSvc()->findObject("/Event/Recon/RecMdcKalTrackCol", dataObject);
    if (nullptr != dataObject)
    {
        sc = dataManSvc->clearSubTree("/Event/Recon/RecMdcKalTrackCol");
        sc = eventSvc()->unregisterObject("/Event/Recon/RecMdcKalTrackCol");
    }
    /// Register new RecMdcKalTrackCol
    RecMdcKalTrackCol *recMdcKalTrackCol = new RecMdcKalTrackCol;
    sc = eventSvc()->registerObject("/Event/Recon/RecMdcKalTrackCol", recMdcKalTrackCol);
    if (sc.isFailure())
    {
        log << MSG::FATAL << "Could not register RecMdcKalTrackCol" << endmsg;
        return StatusCode::FAILURE;
    }
    log << MSG::INFO << "RecMdcKalTrackCol registered successfully!" << endmsg;
    // Clear RecMdcKalHelixSegCol
    dataObject = nullptr;
    sc = eventSvc()->findObject("/Event/Recon/RecMdcKalHelixSegCol", dataObject);
    if (dataObject)
    {
        sc = dataManSvc->clearSubTree("/Event/Recon/RecMdcKalHelixSegCol");
        sc = eventSvc()->unregisterObject("/Event/Recon/RecMdcKalHelixSegCol");
    }
    // Register new RecMdcKalHelixSegCol
    RecMdcKalHelixSegCol *recMdcKalHelixSegCol = new RecMdcKalHelixSegCol;
    sc = eventSvc()->registerObject("/Event/Recon/RecMdcKalHelixSegCol",
                                    recMdcKalHelixSegCol);
    if (sc.isFailure())
    {
        log << MSG::FATAL << "Could not register RecMdcKalHelixSegCol" << endmsg;
        return StatusCode::FAILURE;
    }

    if (m_debug)
    {
        debugTruthHit();
    }

    ///----------------------------------------------------
    /// Loop over RecMdcTrack and do fitting for each track
    ///----------------------------------------------------
    RecMdcTrackCol::iterator it_recMdcTrack = recMdcTrackCol->begin();
    for (; it_recMdcTrack != recMdcTrackCol->end(); it_recMdcTrack++, m_nMdcTrack++)
    {
        // New a RecMdcKalTrack  and a recMdcKalHelixSeg to store into TDS
        RecMdcKalTrack *recMdcKalTrack = new RecMdcKalTrack();
        RecMdcKalHelixSeg *recMdcKalHelixSeg = new RecMdcKalHelixSeg();

        ///-----------------------------------
        /// Create a GenFit track
        ///-----------------------------------
        GenfitTrack *genfitTrack = new GenfitTrack();
        if (m_useTruthSeed)
        {
            SmartDataPtr<Event::McParticleCol> mcParticleCol(eventSvc(), "/Event/MC/McParticleCol");
            genfitTrack->CreateTrack(mcParticleCol);
        }
        else
        {
            genfitTrack->CreateTrack(*(*it_recMdcTrack));
        }

        ///-----------------------------------
        /// Add Mdc hit measurements to track
        ///-----------------------------------
        if (m_useTruthHit)
        {
            SmartDataPtr<Event::MdcMcHitCol> mcMdcMcHitCol(eventSvc(), "/Event/MC/MdcMcHitCol");
            genfitTrack->AddMdcTruthHit(*mcMdcMcHitCol, m_useRecLRAmbig);
        }
        else
        {
            genfitTrack->AddMdcHit(*it_recMdcTrack, m_useRecLRAmbig);
        }

        /// Loop over 5 particle hypothesis: e,mu,pi,K,p
        for (unsigned int PidType = 0; PidType < NPID; PidType++)
        {
            genfitTrack->AddTrackRep(PidType, (*it_recMdcTrack)->charge());
            genfitTrack->SetDebug(m_debug, PidType);
            // debugDoca(*it_recMdcTrack,genfitTrack);//yzhang debug

            ///-----------------------------------
            /// call genfit fitting procedure
            ///-----------------------------------
            m_genfitFitter->ProcessTrack(genfitTrack, m_resortHits);

            ///-----------------------------------
            /// Extrapolate track to poca
            ///-----------------------------------
            Helix pocaHelix(HepPoint3D(0, 0, 0), Hep3Vector(0, 0, 0), 1);
            GetFittedStatePOCA(pocaHelix, genfitTrack, PidType);

            ///-----------------------------------
            /// Store track
            ///-----------------------------------
            const genfit::FitStatus *fitState = genfitTrack->GetFitStatus(PidType);
            log << MSG::DEBUG << "evt " << m_evt << " fit result: get status OK? PidType "
                << PidType << " fittedState==0 " << (0 == fitState) << " isFitted " << fitState->isFitted()
                << " isConvergedFully " << fitState->isFitConvergedFully() << " ndf " << fitState->getNdf()
                << endmsg;
            if (fitState->isFitted() && fitState->isFitConvergedFully() && fitState->getNdf() > m_ndfCut && fitState->getChi2() < m_chi2Cut)
            {
                m_fitSuccess[PidType]++;

                /// Store track to TDS
                genfitTrack->StoreKalTrack(PidType, *(*it_recMdcTrack), recMdcKalTrack, recMdcKalHelixSeg, pocaHelix);
            }
            else
            {
                genfitTrack->StoreMdcTrack(PidType, *(*it_recMdcTrack), recMdcKalTrack);
            }

            debugTrack(PidType, genfitTrack, (*it_recMdcTrack), pocaHelix);

            // if (m_showDisplay)
            //     m_display->addEvent(genfitTrack->GetTrack());
            // if (m_display)
            //     m_display->open();

            /// Store RecMdcKalTrack and RecMdcKalHelixSeg to TDS
            // HelixSegRefVec helixSegRefVec;
            // helixSegRefVec->push_back(recMdcKalHelixSeg);
            // SmartRef<RecMdcKalHelixSeg> recMdcKalHelixSegVec(helixSegRefVec);
            // recMdcKalHelixSegCol->push_back(recMdcKalHelixSegVec);
            // recMdcKalTrack->setVecHelixSegs(recMdcKalHelixSegVec, PidType);
        } // end loop over particle type

        delete genfitTrack;
        /// Store RecMdcKalTrack to TDS
        recMdcKalTrackCol->push_back(recMdcKalTrack);

    } // end loop over a track

    if (m_debug > 0 || m_tuple)
    {
        debugEvent();
    }

    return StatusCode::SUCCESS;
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * *

StatusCode GenfitAlg::finalize()
{
    MsgStream log(msgSvc(), name());
    log << MSG::INFO << " GenfitAlg in finalize()" << endmsg;

    m_genfitFitter->WriteHist();
    log << MSG::INFO << "GenfitAlg nRecTrack=" << m_nMdcTrack << " success e "
        << m_fitSuccess[0] << " mu " << m_fitSuccess[1] << " pi " << m_fitSuccess[2]
        << " K " << m_fitSuccess[3] << " p " << m_fitSuccess[4] << endmsg;
    if (m_nMdcTrack > 0)
    {
        log << MSG::INFO << "GenfitAlg Success rate = " << std::endl;
        for (int i = 0; i < 5; i++)
        {
            log << MSG::INFO << Form("%d %2.2f", i, ((float)m_fitSuccess[i]) / m_nMdcTrack)
                << endmsg;
        }
    }
    // if (m_display){
    //     while (1)
    //     {
    //         std::cout << "Press any key to finish..." << std::endl;
    //         // system ("pause");
    //     }
    // }
    delete m_genfitFitter;
    return StatusCode::SUCCESS;
}

void GenfitAlg::debugTrack(int PidType, const GenfitTrack *genfitTrack, const RecMdcTrack *recMdcTrack, Helix &pocaHelix)
{
    MsgStream log(msgSvc(), name());
    SmartDataPtr<Event::EventHeader> eventHeader(eventSvc(),
                                                 "/Event/EventHeader");
    /// Get fit status
    const genfit::FitStatus *fitState = genfitTrack->GetFitStatus(PidType);
    // double chi2 = fitState->getChi2();
    // double ndf = fitState->getNdf();
    // int isFitted = fitState->isFitted();
    // int isConverged = fitState->isFitConverged();
    // int isConvergedFully = fitState->isFitConvergedFully();
    Hep3Vector fittedPos = pocaHelix.x();
    Hep3Vector fittedMom = pocaHelix.momentum();
    TMatrixDSym fittedCov;
    // log << MSG::DEBUG << "evt " << m_evt << " fit result: get status OK? PidType "
    //     // << PidType << " fittedState==0 " << (0 == fittedState) << " isFitted " << isFitted
    //     << " isConverged " << isConverged << " ndf " << ndf << endmsg;
    // if ((0 != fitState) || (!isFitted) || !isConvergedFully || (ndf < m_ndfCut))
    // {
    //     log << MSG::DEBUG << " fitting failed" << endmsg;
    // }
    // else
    // {
    //     log << MSG::DEBUG << "evt " << m_evt << " fit result: Pos("
    //     << fittedPos.x() << " " << fittedPos.y() << " " << fittedPos.z()
    //     << ") mom(" << fittedMom.x() << " " << fittedMom.y() << " " << fittedMom.z()
    //     << ") p_tot " << fittedMom.mag() << " pt " << fittedMom.perp() << " chi2 " << chi2 << " ndf " << ndf << endmsg;
    // }

    /// fill tuple
    if (m_tuple)
    {
        m_time[PidType] = (double)(clock() - m_timer) / CLOCKS_PER_SEC;
        m_firstPosKal[PidType][0] = fittedPos.x();
        m_firstPosKal[PidType][1] = fittedPos.y();
        m_firstPosKal[PidType][2] = fittedPos.z();
        m_firstMomKalP[PidType] = fittedMom.mag();
        m_firstMomKalPt[PidType] = fittedMom.perp();

        // m_pocaPosKal[PidType][0] = pocaToOrigin_pos.X();
        // m_pocaPosKal[PidType][1] = pocaToOrigin_pos.Y();
        // m_pocaPosKal[PidType][2] = pocaToOrigin_pos.Z();
        // m_pocaMomKal[PidType][0] = pocaToOrigin_mom.X();
        // m_pocaMomKal[PidType][1] = pocaToOrigin_mom.Y();
        // m_pocaMomKal[PidType][2] = pocaToOrigin_mom.Z();
        // m_pocaMomKalP[PidType] = pocaToOrigin_mom.Mag();
        // m_pocaMomKalPt[PidType] = pocaToOrigin_mom.Perp();

        m_nDofKal[PidType] = fitState->getNdf();
        m_chi2Kal[PidType] = fitState->getChi2();
        m_convergeKal[PidType] = fitState->isFitConvergedFully();
        m_isFittedKal[PidType] = fitState->isFitted();
        m_nHitFailedKal[PidType] = fitState->getNFailedPoints();
        m_nHitFitted[PidType] = genfitTrack->GetNumPointsWithFittedInfo();
    }

    HepPoint3D pocaPosMc(1e9 * unit::cm, 1e9 * unit::cm, 1e9 * unit::cm);
    Hep3Vector pocaMomMc(1e9 * unit::GeV, 1e9 * unit::GeV, 1e9 * unit::GeV);
    // HepPoint3D pocaPosMcTest(1e9*unit::cm,1e9*unit::cm,1e9*unit::cm);
    // Hep3Vector pocaMomMcTest(1e9*unit::GeV,1e9*unit::GeV,1e9*unit::GeV);
    /// debug RecMdcTrack match with truth for the first PidType
    /// retrieve EventNavigator
    SmartDataPtr<EventNavigator> navigator(eventSvc(), "/Event/Navigator");
    if (!navigator)
    {
        log << MSG::WARNING << " Unable to retrieve EventNavigator" << endmsg;
    }

    McParticleVector mcParticles;
    // use navigator
    if (navigator)
    {
        mcParticles = navigator->getMcParticles(recMdcTrack);
    }
    if (mcParticles.size() <= 0)
    {
        SmartDataPtr<Event::McParticleCol> mcParticleCol(
            eventSvc(), "/Event/MC/McParticleCol");
        Event::McParticleCol::iterator iter_mc = mcParticleCol->begin();
        for (; iter_mc != mcParticleCol->end(); iter_mc++)
        {
            if (!(*iter_mc)->primaryParticle())
                continue;
            // now push all the primary particles into the matched list
            // FIXME match by track parameter
            mcParticles.push_back(*iter_mc);
        }
    }
    if (m_tuple)
    {

        m_mcIndex = 0;
        for (McParticleVector::iterator mcParticles_iter = mcParticles.begin();
             mcParticles_iter != mcParticles.end(); mcParticles_iter++)
        {
            // if(!MdcTrackHelper::instance()->getTruthPOCAPositionAndMomentum(
            //       *mcParticles_iter,pocaPosMc,pocaMomMc)){
            //   log<<MSG::ERROR<<"Could not find navigated McParticle"<<endmsg;
            //   continue;
            // }

            /// Create a helix
            pocaPosMc = (*mcParticles_iter)->initialPosition().v();
            pocaMomMc = (*mcParticles_iter)->initialFourMomentum().v();
            // log<<MSG::DEBUG<<"Truth pocaMomMcTestTest("<<pocaPosMcTest.x()<<","
            //   <<pocaPosMcTest.y()<<","<<pocaPosMcTest.z()<<")"<<" pocaMomMcTest("
            //   <<pocaMomMcTest.x()<<","<<pocaMomMcTest.y()<<","<<pocaMomMcTest.z()
            //   <<") p="<<pocaMomMcTest.mag()<<" pt="<<pocaMomMcTest.perp()<<endmsg;
            /// convert the pivot to origin
            log << MSG::DEBUG << "Truth pocaPosMc(" << pocaPosMc.x() << ","
                << pocaPosMc.y() << "," << pocaPosMc.z() << ")" << " pocaMomMc("
                << pocaMomMc.x() << "," << pocaMomMc.y() << "," << pocaMomMc.z()
                << ") p=" << pocaMomMc.mag() << " pt=" << pocaMomMc.perp() << endmsg;
            if (m_tuple)
            {
                m_pocaPosMc[m_mcIndex][0] = pocaPosMc.x();
                m_pocaPosMc[m_mcIndex][1] = pocaPosMc.y();
                m_pocaPosMc[m_mcIndex][2] = pocaPosMc.z();
                m_pocaMomMc[m_mcIndex][0] = pocaMomMc.x();
                m_pocaMomMc[m_mcIndex][1] = pocaMomMc.y();
                m_pocaMomMc[m_mcIndex][2] = pocaMomMc.z();
                m_pocaMomMcP[m_mcIndex] = pocaMomMc.mag();
                m_pocaMomMcPt[m_mcIndex] = pocaMomMc.perp();
                m_mcIndex++;
            }
        }
    } // end of debug MC truth

    HepPoint3D pocaPosMdc = recMdcTrack->poca();
    Hep3Vector pocaMomMdc = recMdcTrack->p3();
    MdcDigiVec mdcDigiVec = m_rawDataProviderSvc->getMdcDigiVec();
    log << MSG::INFO << " run " << eventHeader->runNumber() << " evt "
        << eventHeader->eventNumber()
        << " nDigi=" << mdcDigiVec.size() << " nHitMdc " << recMdcTrack->getNhits()
        << " nHitKalInput " << genfitTrack->GetNumPoints() << endmsg;

    if (m_tuple)
    {
        m_run = eventHeader->runNumber();
        m_evt = eventHeader->eventNumber();
        m_pidIndex = 5;
        m_tkId = recMdcTrack->trackId();
        m_pocaPosMdc[0] = pocaPosMdc.x();
        m_pocaPosMdc[1] = pocaPosMdc.y();
        m_pocaPosMdc[2] = pocaPosMdc.z();
        m_pocaMomMdc[0] = pocaMomMdc.x();
        m_pocaMomMdc[1] = pocaMomMdc.y();
        m_pocaMomMdc[2] = pocaMomMdc.z();
        m_nDigi = mdcDigiVec.size();
#ifdef CGEM
        m_nClusterCgem = recMdcTrack->getVecClusters().size();
#endif
        m_nHitKalInput = genfitTrack->GetNumPoints();
    }
    if (!m_useTruthHit)
    {
        HitRefVec hitList = recMdcTrack->getVecHits();
        HitRefVec::iterator recHit_iter = hitList.begin();
        for (int iRecHit = 0; recHit_iter != hitList.end(); recHit_iter++, iRecHit++)
        {
            log << MSG::DEBUG << "RecMdcHit " << iRecHit
                << "(" << MdcID::layer((*recHit_iter)->getMdcId())
                << "," << MdcID::wire((*recHit_iter)->getMdcId())
                << ") dd left " << (*recHit_iter)->getDriftDistLeft() * unit::cm
                << " right " << (*recHit_iter)->getDriftDistRight() * unit::cm << endmsg;

            TVector3 pocaToHit(1e9 * unit::cm, 1e9 * unit::cm, 1e9 * unit::cm);
            TVector3 pocaDir(1e9 * unit::cm, 1e9 * unit::cm, 1e9 * unit::cm);
            TVector3 pocaOnWire(1e9 * unit::cm, 1e9 * unit::cm, 1e9 * unit::cm);
            TVector3 mc_pocaToHit(1e9 * unit::cm, 1e9 * unit::cm, 1e9 * unit::cm);
            TVector3 mc_pocaDir(1e9 * unit::cm, 1e9 * unit::cm, 1e9 * unit::cm);
            TVector3 mc_pocaOnWire(1e9 * unit::cm, 1e9 * unit::cm, 1e9 * unit::cm);
            const MdcGeoWire *wire = mdcGeomSvc->Wire(MdcID::layer((*recHit_iter)->getMdcId()), MdcID::wire((*recHit_iter)->getMdcId()));
            HepPoint3D forWard = wire->Forward() * unit::mm;
            HepPoint3D backWard = wire->Backward() * unit::mm;
            TVector3 end0;
            TVector3 end1;
            for (int i = 0; i < 3; i++)
            {
                end0[i] = backWard[i];
                end1[i] = forWard[i];
            }
            double doca(1e9);
            double mc_doca(1e9);
            // log << MSG::DEBUG << "rec track pos " << endmsg;
            // log << MSG::DEBUG << pocaToOrigin_pos.x() << " " << pocaToOrigin_pos.y() << " " << pocaToOrigin_pos.z() << endmsg;
            // log << MSG::DEBUG << "rec track mom " << endmsg;
            // log << MSG::DEBUG << pocaToOrigin_mom.x() << " " << pocaToOrigin_mom.y() << " " << pocaToOrigin_mom.z() << endmsg;
            // log << MSG::DEBUG << "mc track pos " << endmsg;
            log << MSG::DEBUG << pocaPosMc.x() << " " << pocaPosMc.y() << " " << pocaPosMc.z() << endmsg;
            log << MSG::DEBUG << "mc track mom " << endmsg;
            log << MSG::DEBUG << pocaMomMc.x() << " " << pocaMomMc.y() << " " << pocaMomMc.z() << endmsg;
            try
            {
                // m_genfitFitter->ExtrapolateToHit(pocaToHit, pocaDir, pocaOnWire, doca,
                //                                  genfitTrack, pocaToOrigin_pos, pocaToOrigin_mom, end0, end1);
                m_genfitFitter->ExtrapolateToHit(mc_pocaToHit, mc_pocaDir, pocaOnWire, mc_doca,
                                                 genfitTrack, TVector3(pocaPosMc.x(), pocaPosMc.y(), pocaPosMc.z()),
                                                 TVector3(pocaMomMc.x(), pocaMomMc.y(), pocaMomMc.z()), end0, end1);
                log << MSG::DEBUG << "poca on track" << endmsg;
                log << MSG::DEBUG << pocaToHit.x() << " " << pocaToHit.y() << " " << pocaToHit.z() << endmsg;
                log << MSG::DEBUG << "poca on wire" << endmsg;
                log << MSG::DEBUG << pocaOnWire.x() << " " << pocaOnWire.y() << " " << pocaOnWire.z() << endmsg;
                log << MSG::DEBUG << "mc poca on track" << endmsg;
                log << MSG::DEBUG << mc_pocaToHit.x() << " " << mc_pocaToHit.y() << " " << mc_pocaToHit.z() << endmsg;
                log << MSG::DEBUG << "mc poca on wire " << endmsg;
                log << MSG::DEBUG << mc_pocaOnWire.x() << " " << mc_pocaOnWire.y() << " " << mc_pocaOnWire.z() << endmsg;
            }
            catch (...)
            {
                log << MSG::DEBUG << "extrapolate to hit failed" << endmsg;
            }
            log << MSG::DEBUG << "(" << MdcID::layer((*recHit_iter)->getMdcId()) << ","
                << MdcID::wire((*recHit_iter)->getMdcId())
                << ") ext track doca " << doca << " ext mc doca " << mc_doca
                << " drift " << (*recHit_iter)->getDriftDistLeft() << endmsg;
            if (m_tuple)
            {
                m_mdcHitDriftT[iRecHit] = (*recHit_iter)->getDriftT() * unit::ns;
                m_mdcHitDriftDl[iRecHit] = (*recHit_iter)->getDriftDistLeft() * unit::cm;
                m_mdcHitDriftDr[iRecHit] = (*recHit_iter)->getDriftDistRight() * unit::cm;
                int layerID = MdcID::layer((*recHit_iter)->getMdcId());
                int wireID = MdcID::wire((*recHit_iter)->getMdcId());
                m_mdcHitLr[iRecHit] = (*recHit_iter)->getFlagLR();
                m_mdcHitLayer[iRecHit] = layerID;
                m_mdcHitWire[iRecHit] = wireID;
                m_mdcHitExpDoca[iRecHit] = doca;
                m_mdcHitMcTkId[iRecHit] = m_truthTkId[layerID][wireID];
                m_mdcHitMcLr[iRecHit] = m_truthLr[layerID][wireID];
                m_mdcHitMcDrift[iRecHit] = m_truthDrift[layerID][wireID];
                m_mdcHitMcX[iRecHit] = m_truthPos[layerID][wireID][0];
                m_mdcHitMcY[iRecHit] = m_truthPos[layerID][wireID][1];
                m_mdcHitMcZ[iRecHit] = m_truthPos[layerID][wireID][2];
                m_mdcHitExpMcPocaX[iRecHit] = mc_pocaToHit[0];
                m_mdcHitExpMcPocaY[iRecHit] = mc_pocaToHit[1];
                m_mdcHitExpMcPocaZ[iRecHit] = mc_pocaToHit[2];
                // m_mdcHitExpMcPocawireIDX[iRecHit] = mc_pocaOnwireID[0];
                // m_mdcHitExpMcPocawireIDY[iRecHit] = mc_pocaOnwireID[1];
                // m_mdcHitExpMcPocawireIDZ[iRecHit] = mc_pocaOnwireID[2];
                m_mdcHitExpMcDoca[iRecHit] = mc_doca;
                // m_mdcHitErr[iRecHit] = genfitTrack->GetMdcCalibFunSvc()->getSigma(
                //                            layerID, (*recHit_iter)->getFlagLR(),
                //                            fabs((*recHit_iter)->getDriftDistLeft() * unit::mm)) *
                //                        unit::mm;
            } // end of tuple
        } // end of loop over RecMdcHit
    }
    else
    {
        SmartDataPtr<Event::MdcMcHitCol> mcMdcMcHitCol(eventSvc(),
                                                       "/Event/MC/MdcMcHitCol");
        if (mcMdcMcHitCol)
        {
            log << MSG::DEBUG << "nTruthHit=" << mcMdcMcHitCol->size() << endmsg;
        }
        else
        {
            log << MSG::DEBUG << "Could not find navigated MdcMcHitCol" << endmsg;
            return;
        }
        Event::MdcMcHitCol::iterator iter_mcHit = mcMdcMcHitCol->begin();
        for (int iRecHit = 0; iter_mcHit != mcMdcMcHitCol->end(); iter_mcHit++, iRecHit++)
        {
            int layer = MdcID::layer((*iter_mcHit)->identify());
            int wire = MdcID::wire((*iter_mcHit)->identify());
            TVector3 pocaToHit(1e9 * unit::cm, 1e9 * unit::cm, 1e9 * unit::cm);
            TVector3 pocaDir(1e9 * unit::cm, 1e9 * unit::cm, 1e9 * unit::cm);
            double mc_doca(1e9);
            const MdcGeoWire *geoWire = mdcGeomSvc->Wire(layer, wire);
            HepPoint3D forWard = geoWire->Forward() * unit::mm;
            HepPoint3D backWard = geoWire->Backward() * unit::mm;
            TVector3 end0;
            TVector3 end1;
            for (int i = 0; i < 3; i++)
            {
                end0[i] = backWard[i];
                end1[i] = forWard[i];
            }
            TVector3 mc_pocaToHit(1e9 * unit::cm, 1e9 * unit::cm, 1e9 * unit::cm);
            TVector3 mc_pocaDir(1e9 * unit::cm, 1e9 * unit::cm, 1e9 * unit::cm);
            TVector3 mc_pocaOnWire(1e9 * unit::cm, 1e9 * unit::cm, 1e9 * unit::cm);
            try
            {
                m_genfitFitter->ExtrapolateToHit(mc_pocaToHit, mc_pocaDir, mc_pocaOnWire, mc_doca,
                                                 genfitTrack, TVector3(pocaPosMc.x(), pocaPosMc.y(), pocaPosMc.z()),
                                                 TVector3(pocaMomMc.x(), pocaMomMc.y(), pocaMomMc.z()), end0, end1, m_debug);
                log << MSG::DEBUG << "mc poca on track of hit " << layer << "," << wire << " ep0 "
                    << end0[0] << " " << end0[1] << " " << end0[2] << " ep1 " << end1[0] << " " << end1[1] << " " << end1[2] << endmsg;
                log << MSG::DEBUG << mc_pocaToHit.x() << " " << mc_pocaToHit.y() << " " << mc_pocaToHit.z() << endmsg;
                log << MSG::DEBUG << "mc poca on wire of hit " << layer << "," << wire << endmsg;
                log << MSG::DEBUG << mc_pocaOnWire.x() << " " << mc_pocaOnWire.y() << " " << mc_pocaOnWire.z() << endmsg;
            }
            catch (...)
            {
                log << MSG::DEBUG << "extrapolate to hit failed" << endmsg;
            }
            m_mdcHitLayer[iRecHit] = layer;
            m_mdcHitWire[iRecHit] = wire;
            m_mdcHitMcTkId[iRecHit] = m_truthTkId[layer][wire];
            m_mdcHitMcLr[iRecHit] = m_truthLr[layer][wire];
            m_mdcHitMcDrift[iRecHit] = m_truthDrift[layer][wire];
            m_mdcHitMcX[iRecHit] = m_truthPos[layer][wire][0];
            m_mdcHitMcY[iRecHit] = m_truthPos[layer][wire][1];
            m_mdcHitMcZ[iRecHit] = m_truthPos[layer][wire][2];
            m_mdcHitExpMcPocaX[iRecHit] = mc_pocaToHit[0];
            m_mdcHitExpMcPocaY[iRecHit] = mc_pocaToHit[1];
            m_mdcHitExpMcPocaZ[iRecHit] = mc_pocaToHit[2];
            m_mdcHitExpMcPocaWireX[iRecHit] = mc_pocaOnWire[0];
            m_mdcHitExpMcPocaWireY[iRecHit] = mc_pocaOnWire[1];
            m_mdcHitExpMcPocaWireZ[iRecHit] = mc_pocaOnWire[2];
            m_mdcHitExpMcDoca[iRecHit] = mc_doca;
            m_mdcHitExpMcDoca[iRecHit] = mc_doca;
        }
    } // end of fill truth hit
} // end of debugTrack

void GenfitAlg::debugEvent()
{
    if (m_tuple){
        StatusCode sc = m_tuple->write();
    }
}

void GenfitAlg::debugDoca(RecMdcTrack *recMdcTrack, const GenfitTrack *genfitTrack)
{
    MsgStream log(msgSvc(), name());

    /// Get Poca of truth
    HepPoint3D poca(1e9 * unit::cm, 1e9 * unit::cm, 1e9 * unit::cm);
    Hep3Vector mom_poca(1e9 * unit::GeV, 1e9 * unit::GeV, 1e9 * unit::GeV);

    SmartDataPtr<Event::McParticleCol> mcParticleCol(
        eventSvc(), "/Event/MC/McParticleCol");
    Event::McParticleCol::iterator iter_mc = mcParticleCol->begin();
    for (; iter_mc != mcParticleCol->end(); iter_mc++)
    {
        if (!(*iter_mc)->primaryParticle())
            continue;
        // now push all the primary particles into the matched list
        // FIXME match by track parameter
        if (!MdcTrackHelper::instance()->getTruthPOCAPositionAndMomentum(
                *iter_mc, poca, mom_poca))
        {
            log << MSG::ERROR << "Could not find navigated McParticle" << endmsg;
            continue;
        }
        poca = (*iter_mc)->initialPosition().v();
        mom_poca = (*iter_mc)->initialFourMomentum().v();
        log << MSG::DEBUG << "Truth poca(" << poca.x() << "," << poca.y() << ","
            << poca.z() << ")cm " << " mom_poca(" << mom_poca.x() << "," << mom_poca.y()
            << "," << mom_poca.z() << ") p=" << mom_poca.mag() << " pt="
            << mom_poca.perp() << endmsg;

        HitRefVec hitList = recMdcTrack->getVecHits();
        HitRefVec::iterator recHit_iter = hitList.begin();
        for (int iRecHit = 0; recHit_iter != hitList.end(); recHit_iter++, iRecHit++)
        {
            log << MSG::DEBUG << "RecMdcHit " << iRecHit
                << "(" << MdcID::layer((*recHit_iter)->getMdcId())
                << "," << MdcID::wire((*recHit_iter)->getMdcId())
                << ") dd left " << (*recHit_iter)->getDriftDistLeft() * unit::cm;
            const MdcGeoWire *wire = mdcGeomSvc->Wire(
                MdcID::layer((*recHit_iter)->getMdcId()),
                MdcID::wire((*recHit_iter)->getMdcId()));
            HepPoint3D forWard = wire->Forward() * unit::mm;
            HepPoint3D backWard = wire->Backward() * unit::mm;
            TVector3 end0;
            TVector3 end1;
            for (int i = 0; i < 3; i++)
            {
                end0[i] = forWard[i];
                end1[i] = backWard[i];
            }
            TVector3 pocaToHit(1e9 * unit::cm, 1e9 * unit::cm, 1e9 * unit::cm);
            TVector3 pocaDir(1e9 * unit::cm, 1e9 * unit::cm, 1e9 * unit::cm);
            TVector3 pocaOnWire(1e9 * unit::cm, 1e9 * unit::cm, 1e9 * unit::cm);
            double doca(1e9);
            m_genfitFitter->ExtrapolateToHit(pocaToHit, pocaDir, pocaOnWire, doca,
                                             genfitTrack, TVector3(poca.x(), poca.y(), poca.z()),
                                             TVector3(mom_poca.x(), mom_poca.y(), mom_poca.z()), end0, end1);
            // log<<MSG::DEBUG<<"extrapolate to hit failed"<<endmsg;
            log << MSG::DEBUG << " extdoca " << doca << endmsg;
        } // end of loop over hit
    }
} // end of debugDoca

void GenfitAlg::debugTruthHit()
{
    MsgStream log(msgSvc(), name());
    SmartDataPtr<Event::MdcMcHitCol> mcMdcMcHitCol(eventSvc(),
                                                   "/Event/MC/MdcMcHitCol");
    if (mcMdcMcHitCol)
    {
        if (m_tuple)
            m_nHitMc = mcMdcMcHitCol->size();
        log << MSG::DEBUG << "nTruthHit=" << mcMdcMcHitCol->size() << endmsg;
    }
    else
    {
        log << MSG::DEBUG << "Could not find navigated MdcMcHitCol" << endmsg;
        return;
    }
    for (int i = 0; i < 43; i++)
    {
        for (int j = 0; j < 288; j++)
        {
            m_truthDrift[i][j] = -99;
            m_truthLr[i][j] = -10;
            m_truthTkId[i][j] = -1e9;
            for (int k = 0; k < 3; k++)
            {
                m_truthPos[i][j][k] = -1e9;
            }
        }
    }
    Event::MdcMcHitCol::iterator iter_mcHit = mcMdcMcHitCol->begin();
    for (; iter_mcHit != mcMdcMcHitCol->end(); iter_mcHit++)
    {
        int layer = MdcID::layer((*iter_mcHit)->identify());
        int wire = MdcID::wire((*iter_mcHit)->identify());
        m_truthTkId[layer][wire] = (*iter_mcHit)->getTrackIndex();
        m_truthLr[layer][wire] = (*iter_mcHit)->getPositionFlag();
        m_truthDrift[layer][wire] = (*iter_mcHit)->getDriftDistance() * unit::mm;
        m_truthPos[layer][wire][0] = (*iter_mcHit)->getPositionX() * unit::mm;
        m_truthPos[layer][wire][1] = (*iter_mcHit)->getPositionY() * unit::mm;
        m_truthPos[layer][wire][2] = (*iter_mcHit)->getPositionZ() * unit::mm;
        log << MSG::DEBUG << "TruthHit(" << layer << "," << wire
            << ") tk " << (*iter_mcHit)->getTrackIndex()
            << " dd " << (*iter_mcHit)->getDriftDistance() * unit::mm
            << " lr " << (*iter_mcHit)->getPositionFlag()
            << " pos(" << (*iter_mcHit)->getPositionX()
            << "," << (*iter_mcHit)->getPositionY()
            << "," << (*iter_mcHit)->getPositionZ() << ")" << endmsg;
    }
}

bool GenfitAlg::GetFittedStatePOCA(Helix &helix, GenfitTrack *genfitTrack, int repID, bool biased) const
{

    MsgStream log(msgSvc(), name());
    if (!genfitTrack)
    {
        log << MSG::ERROR << "GenfitTrack is null" << endmsg;
        return false;
    }
    const genfit::FitStatus *fitState = genfitTrack->GetFitStatus(repID);
    if (nullptr == fitState)
    {
        return false;
    }

    ///-----------------------------------------------
    /// inner extrapolate track to the POCA to origin
    ///-----------------------------------------------
    TVector3 origin(0., 0., 0.);
    TVector3 pocaToOrigin_pos(1e9 * unit::cm, 1e9 * unit::cm, 1e9 * unit::cm);
    TVector3 pocaToOrigin_mom(1e9 * unit::GeV, 1e9 * unit::GeV, 1e9 * unit::GeV);
    if (m_genfitFitter->ExtrapolateToPoint(pocaToOrigin_pos, pocaToOrigin_mom, genfitTrack, origin) > 1e6 * unit::cm)
    {
        log << MSG::DEBUG << "Extrapolate to origin failed" << endmsg;
        return false;
    }
    log << MSG::DEBUG << "pocaToOrigin_pos " << pocaToOrigin_pos.X() << " " << pocaToOrigin_pos.Y() << " " << pocaToOrigin_pos.Z() << " pocaToOrigin_mom " << pocaToOrigin_mom.X() << " " << pocaToOrigin_mom.Y() << " " << pocaToOrigin_mom.Z() << " p " << pocaToOrigin_mom.Mag() << " pt " << pocaToOrigin_mom.Perp() << endmsg;

    /// Track status at last hit
    Helix *helixTemp = new Helix(HepPoint3D(pocaToOrigin_pos.X(), pocaToOrigin_pos.Y(), pocaToOrigin_pos.Z()),
                                 Hep3Vector(pocaToOrigin_mom.X(), pocaToOrigin_mom.Y(), pocaToOrigin_mom.Z()), genfitTrack->GetPDGCharge(repID));
    helixTemp->pivot(HepPoint3D(0., 0., 0.));

    helix = *helixTemp;
    delete helixTemp;

    return true;
}

StatusCode GenfitAlg::initializeMdcGeomSvc()
{
    MsgStream log(msgSvc(), name());
    /// Get MdcGeomSvc
    StatusCode sc = service("MdcGeomSvc", mdcGeomSvc, true);
    if (sc.isFailure())
    {
        log << MSG::FATAL << "Could not load MdcGeomSvc!" << endmsg;
        return StatusCode::FAILURE;
    }
    isMdcGeomSvcNotInit = false; // Set the flag to false after initialization
    return StatusCode::SUCCESS;
}

