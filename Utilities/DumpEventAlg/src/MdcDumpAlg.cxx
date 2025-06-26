#include "MdcDumpAlg.h"
#include "EventModel/EventHeader.h"
#include "EvTimeEvent/RecEsTime.h"
#include "GaudiKernel/Algorithm.h"
#include "GaudiKernel/Bootstrap.h"
#include "GaudiKernel/IDataProviderSvc.h"
#include "GaudiKernel/IPartPropSvc.h"
#include "GaudiKernel/ISvcLocator.h"
#include "GaudiKernel/MsgStream.h"
#include "GaudiKernel/PropertyMgr.h"
#include "GaudiKernel/SmartDataPtr.h"
#include "Identifier/MdcID.h"
#include "McTruth/McParticle.h"
#include "McTruth/MdcMcHit.h"
#include "MdcCalibFunSvc/IMdcCalibFunSvc.h"
#include "MdcGeomSvc/IMdcGeomSvc.h"
#include "MdcRawEvent/MdcDigi.h"
#include "MdcRecEvent/RecMdcHit.h"
#include "MdcRecEvent/RecMdcTrack.h"
#include "MdcRecEvent/RecMdcKalTrack.h"
#include "MdcTrackHelper/MdcTrackUtil.h"
#include "MdcGeomSvc/IMdcGeomSvc.h"
#include "RawEvent/RawDataUtil.h"
#include "RawDataProviderSvc/IRawDataProviderSvc.h"

#include <iostream>
#include <sstream>

using namespace Event;

MdcDumpAlg::MdcDumpAlg(const std::string &name, ISvcLocator *pSvcLocator) : Algorithm(name, pSvcLocator)
{
    declareProperty("debug",          m_debug = false);
    declareProperty("csvFileName",    m_csvFileName = "data.csv");
    declareProperty("maxBatchSize",   m_maxBatchSize = 50000);
    declareProperty("getDigiFlag",    m_getDigiFlag = 0);
}

bool compareDigiId(MdcDigi *digi1, MdcDigi *digi2)
{
    return digi1->identify().get_value() < digi2->identify().get_value();
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * *
StatusCode MdcDumpAlg::initialize()
{
    MsgStream log(msgSvc(), name());
    log << MSG::INFO << "in initialize()" << endmsg;

    m_iEvent = 0;
    m_iFile = 0;

    /// Get MdcTrackUtil
    m_mdcTrackUtil = MdcTrackUtil::instance();

    /// Get RawDataProviderSvc
    StatusCode sc = service("RawDataProviderSvc", m_rawDataProviderSvc);
    if (sc.isFailure())
    {
        log << MSG::FATAL << "Could not load RawDataProviderSvc!" << endmsg;
        return StatusCode::FAILURE;
    }

    /// Get MdcCalibFunSvc
    sc = service("MdcCalibFunSvc", m_mdcCalibFunSvc);
    if (sc.isFailure())
    {
        log << MSG::FATAL << "Could not load MdcCalibFunSvc!" << endmsg;
        return StatusCode::FAILURE;
    }

    /// Get MdcGeomSvc
    sc = service("MdcGeomSvc", m_mdcGeomSvc);
    if (sc.isFailure())
    {
        log << MSG::FATAL << "Could not load MdcGeomSvc!" << endmsg;
        return StatusCode::FAILURE;
    }

    return StatusCode::SUCCESS;
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * *
StatusCode MdcDumpAlg::execute()
{
    MsgStream log(msgSvc(), name());
    log << MSG::INFO << "in execute()" << endmsg;

    /// Get EventHeader
    SmartDataPtr<Event::EventHeader> eventHeader(eventSvc(), "/Event/EventHeader");
    if (!eventHeader)
    {
        std::cout << "Could not find Event Header" << std::endl;
        return StatusCode::SUCCESS;
    }

    m_run = eventHeader->runNumber();
    m_evt = eventHeader->eventNumber();
    if (m_debug)
    {
        std::cout << m_run << " " << m_evt << std::endl;
    }

    initializeTruthMap();

    getEventInfo();

    if (!dumpCsvFile())
    {
        return StatusCode::FAILURE;
    }

    m_iEvent++;

    return StatusCode::SUCCESS;
}

void MdcDumpAlg::initializeTruthMap()
{
    // Clear and reinitialize the m_mdcMcHitMap
    for (int i = 0; i < 7000; i++)
    {
        m_mdcMcHitMap[i] = nullptr; // FIXME
    }

    // Clear and reinitialize the turnIdMap
    m_turnIdMap.clear();
    std::map<unsigned int, int>().swap(m_turnIdMap);
    m_mdcTrackUtil->getTurnId(m_turnIdMap);
    if (m_debug)
    {
        for (std::map<unsigned int, int>::iterator it = m_turnIdMap.begin(); it != m_turnIdMap.end(); it++)
        {
            cout << it->first << " " << it->second << endl;
        }
    }
} // end of initEvent

/// open csv file
bool MdcDumpAlg::openCsvFile()
{
    MsgStream log(msgSvc(), name());
    /// close csv files
    if (m_csvFile.is_open())
    {
        m_csvFile.close();
    }

    stringstream fName;
    string temp = m_csvFileName.substr(0, m_csvFileName.rfind("."));
    fName.str("");
    fName << temp << "_" << m_iFile << ".csv";
    m_csvFile.open(fName.str().c_str(), ios::out);
    if (!m_csvFile.is_open())
    {
        std::cout << "failed to open " << m_csvFileName << std::endl;
        return false;
    }
    else
    {
        std::cout << "open new file:" << fName.str() << std::endl;
    }

    m_csvFile << "run,event,trackIndex,pid,isSignal,gid,layer,wire,localLayer,sLayer,rawDriftDist,rawDriftDistErr,"
              << "middleX,middleY,posX,posY,posZ,momX,momY,momZ,initialPosX,initialPosY,initialPosZ,initialMomX,initialMomY,initialMomZ" << std::endl;

    m_iFile++;
    return true;
}

bool MdcDumpAlg::dumpCsvFile()
{
    /// open file
    if (m_debug)
        std::cout << "m_iEvent " << m_iEvent << " m_maxBatchSize " << m_maxBatchSize << std::endl;
    if (0 == m_iEvent % m_maxBatchSize)
    {
        if (!openCsvFile())
        {
            if (m_debug)
                std::cout << "Open csv failed!" << std::endl;
            return false;
        }
    }

    /// Get MC particles
    std::unordered_map<int, std::array<double, 6>> mcParticleMap;
    SmartDataPtr<Event::McParticleCol> mcParticleCol(eventSvc(),
                                                     "/Event/MC/McParticleCol");
    if (!mcParticleCol)
    {
        std::cout << "Could not find McParticleCol" << std::endl;
        return false;
    }

    if (m_debug)
    {
        std::cout << "dump McParticle" << std::endl;
    }

    Event::McParticleCol::iterator iterMc = mcParticleCol->begin();
    for (; iterMc != mcParticleCol->end(); iterMc++)
    {
        mcParticleMap[(*iterMc)->trackIndex()] = {
            (*iterMc)->initialPosition().x(),
            (*iterMc)->initialPosition().y(),
            (*iterMc)->initialPosition().z(),
            (*iterMc)->initialFourMomentum().x(),
            (*iterMc)->initialFourMomentum().y(),
            (*iterMc)->initialFourMomentum().z()};
    } // end of loop over McParticleCol

    // Get MdcMcHitCol
    SmartDataPtr<Event::MdcMcHitCol> mdcMcHitCol(eventSvc(),"/Event/MC/MdcMcHitCol");
    if (!mdcMcHitCol)
    {
        std::cout << "Could not find MdcMcHitCol" << std::endl;
        return false;
    }else{
        MdcMcHitCol::iterator iterMcHit=mdcMcHitCol->begin();
        for(;iterMcHit!=mdcMcHitCol->end();iterMcHit++){
            int mdcMcHit_layer=MdcID::layer((*iterMcHit)->identify());
            int mdcMcHit_cell=MdcID::wire((*iterMcHit)->identify());
            int mdcMcHit_gid=m_mdcGeomSvc->Wire(mdcMcHit_layer,mdcMcHit_cell)->Id();
            if(m_mdcMcHitMap[mdcMcHit_gid] == nullptr || ((*iterMcHit)->getDriftDistance() < m_mdcMcHitMap[mdcMcHit_gid]->getDriftDistance())){
                m_mdcMcHitMap[mdcMcHit_gid] = (*iterMcHit);
            }
        }
    }// end of loop over MdcMcHitCol

    /// Get MdcDigiCol
    MdcDigiVec mdcDigiVec = m_rawDataProviderSvc->getMdcDigiVec(m_getDigiFlag);
    MdcDigiVec::iterator iter = mdcDigiVec.begin();
    for (; iter != mdcDigiVec.end(); iter++)
    {
        MdcDigi *mdcDigi = (*iter);
        int trackIndex = mdcDigi->getTrackIndex();
        int isSignal = 0;
        if (trackIndex >= 0)
        {
            isSignal = 1;
        }
        unsigned layer = MdcID::layer(mdcDigi->identify());
        unsigned wire = MdcID::wire(mdcDigi->identify());
        int gid = m_mdcGeomSvc->Wire(layer, wire)->Id();
        int sLayer = m_mdcGeomSvc->SuperLayer(gid)->Id();
        int localLayer = layer % 4;

        double T0Walk = m_mdcCalibFunSvc->getT0(layer, wire) + m_mdcCalibFunSvc->getTimeWalk(layer, mdcDigi->getChargeChannel());
        double rawDriftTime = RawDataUtil::MdcTime(mdcDigi->getTimeChannel()) - m_t0 - T0Walk;
        double rawDriftDist = m_mdcCalibFunSvc->driftTimeToDist(rawDriftTime, layer, wire, 0, 0) / 10.; // mm to cm
        int lrCalib = 2;                                                                                // lr unknown
        int adc = mdcDigi->getChargeChannel();
        double rawDriftDistErr = 0.1 * m_mdcCalibFunSvc->getSigma(layer, lrCalib, rawDriftDist * 10., 0, 0, 0., adc); // Calib special resolution mm -> cm

        HepPoint3D eastP = m_mdcGeomSvc->Wire(layer, wire)->Backward() / 10.; // east,to cm
        HepPoint3D westP = m_mdcGeomSvc->Wire(layer, wire)->Forward() / 10.;  // west,to cm
        TVector3 end0(eastP.x(), eastP.y(), eastP.z());
        TVector3 end1(westP.x(), westP.y(), westP.z());
        float middleX = (end0.x() + end1.x()) / 2.;
        float middleY = (end0.y() + end1.y()) / 2.;

        // Get mdcMcHit        
        float PID = -999;
        double posX = -999;
        double posY = -999;
        double posZ = -999;
        double momX = -999;
        double momY = -999;
        double momZ = -999;
        m_chargeParticle = -999;
        const MdcMcHit *mcHit = m_mdcMcHitMap[gid];
        if (nullptr != mcHit)
        {
            PID = mcHit->getCurrentTrackPID();//FIXME
            if (PID == 11)
            {
                m_chargeParticle = -1;
            }
            else if (PID == -11)
            {
                m_chargeParticle = 1;
            }
            else if (PID == 13)
            {
                m_chargeParticle = -1;
            }
            else if (PID == -13)
            {
                m_chargeParticle = 1;
            }
            else if (PID > 0)
            {
                m_chargeParticle = 1;
            }
            else
            {
                m_chargeParticle = -1;
            }
            posX = mcHit->getPositionX() / 10.; // cm
            posY = mcHit->getPositionY() / 10.;
            posZ = mcHit->getPositionZ() / 10.;
            momX = mcHit->getMomentumX() / 1000.; // GeV
            momY = mcHit->getMomentumY() / 1000.;
            momZ = mcHit->getMomentumZ() / 1000.;
        }

        // match mdcDigi with mcParticle
        double initialPosX = -999;
        double initialPosY = -999;
        double initialPosZ = -999;
        double initialMomX = -999;
        double initialMomY = -999;
        double initialMomZ = -999;
        if (mcParticleMap.find(trackIndex) != mcParticleMap.end())
        {
            const auto &mcParticleData = mcParticleMap[trackIndex];
            initialPosX = mcParticleData[0];
            initialPosY = mcParticleData[1];
            initialPosZ = mcParticleData[2];
            initialMomX = mcParticleData[3];
            initialMomY = mcParticleData[4];
            initialMomZ = mcParticleData[5];
        }

        m_csvFile
            << m_run << ","
            << m_evt << ","
            << trackIndex << ","
            << PID << ","
            << isSignal << ","
            << gid << ","
            << layer << ","
            << wire << ","
            << localLayer << ","
            << sLayer << ","
            << rawDriftDist << ","
            << rawDriftDistErr << ","
            << middleX << ","
            << middleY << ","
            << posX << ","
            << posY << ","
            << posZ << ","
            << momX << ","
            << momY << ","
            << momZ << ","
            << initialPosX << ","
            << initialPosY << ","
            << initialPosZ << ","
            << initialMomX << ","
            << initialMomY << ","
            << initialMomZ << ","
            << endl;
    }

    return true;
} // dumpCvsFile

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * *
StatusCode MdcDumpAlg::finalize()
{
    MsgStream log(msgSvc(), name());
    log << MSG::INFO << "in finalize()" << endmsg;

    /// close csv files
    if (m_csvFile.is_open()){
        m_csvFile.close();
    }

    return StatusCode::SUCCESS;
}

void MdcDumpAlg::getEventInfo()
{
    // /// Get McParticle
    // SmartDataPtr<Event::McParticleCol> mcParticleCol(eventSvc(),
    //                                                  "/Event/MC/McParticleCol");
    // if (!mcParticleCol)
    // {
    //     return;
    // }
    // Event::McParticleCol::iterator iterMc = mcParticleCol->begin();
    // for (; iterMc != mcParticleCol->end(); iterMc++)
    // {
    //     McParticle *mcParticle = (*iterMc);
    //     if (!mcParticle->primaryParticle())
    //         return;
    //     HepPoint3D posMC(mcParticle->initialPosition().x() / 10.,
    //                      mcParticle->initialPosition().y() / 10., mcParticle->initialPosition().z() / 10.);

    //     int pid;
    //     m_mdcTrackUtil->getParticleProperty(mcParticle, pid, m_chargeParticle);
    // }

    /// Get EsTime
    SmartDataPtr<RecEsTimeCol> recEsTimeCol(eventSvc(), "/Event/Recon/RecEsTimeCol");
    if (!recEsTimeCol || recEsTimeCol->size() == 0)
    {
        return;
    }
    RecEsTimeCol::iterator itRecEsTimeCol = recEsTimeCol->begin();
    if (recEsTimeCol->end() != itRecEsTimeCol)
    {
        m_t0 = (*itRecEsTimeCol)->getTest();
        m_t0Stat = (*itRecEsTimeCol)->getStat();
    }

    return;
}
