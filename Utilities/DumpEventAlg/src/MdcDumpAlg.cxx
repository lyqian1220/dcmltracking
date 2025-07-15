#include "MdcDumpAlg.h"
#include "EventModel/EventHeader.h"
#include "EvTimeEvent/RecEsTime.h"
#include "GaudiKernel/Algorithm.h"
#include "GaudiKernel/Bootstrap.h"
#include "GaudiKernel/IDataProviderSvc.h"
#include "GaudiKernel/IPartPropSvc.h"
#include "GaudiKernel/ISvcLocator.h"
#include "GaudiKernel/MsgStream.h"
#include "GaudiKernel/IPartPropSvc.h"
#include "GaudiKernel/PropertyMgr.h"
#include "GaudiKernel/SmartDataPtr.h"
#include <HepPDT/ParticleDataTable.hh>
#include <HepPDT/ParticleID.hh>
#include "Identifier/MdcID.h"
#include "McTruth/McParticle.h"
#include "McTruth/MdcMcHit.h"
#include "MdcCalibFunSvc/IMdcCalibFunSvc.h"
#include "MdcGeomSvc/IMdcGeomSvc.h"
#include "MdcRawEvent/MdcDigi.h"
#include "MdcRecEvent/RecMdcTrack.h"
#include "MdcRecEvent/RecMdcHit.h"
#include "MdcRecEvent/RecMdcKalTrack.h"
#include "MdcTrackHelper/MdcTrackUtil.h"
#include "MdcGeomSvc/IMdcGeomSvc.h"
#include "RawEvent/RawDataUtil.h"
#include "RawDataProviderSvc/IRawDataProviderSvc.h"
#include "CLHEP/Geometry/Point3D.h"
#ifndef ENABLE_BACKWARDS_COMPATIBILITY
typedef HepGeom::Point3D<double> HepPoint3D;
#endif

#include <iostream>
#include <sstream>
#include <map>

DECLARE_COMPONENT(MdcDumpAlg)
MdcDumpAlg::MdcDumpAlg(const std::string &name, ISvcLocator *pSvcLocator) : Algorithm(name, pSvcLocator)
{
    declareProperty("debug", debug = false);
    declareProperty("csvFileName", csvFileName = "data.csv");
    declareProperty("maxBatchSize", maxBatchSize = 50000);
}

bool compareDigiId(MdcDigi *digi1, MdcDigi *digi2, IMdcGeomSvc *mdcGeomSvc)
{
    int gid1 = mdcGeomSvc->Wire(MdcID::layer(digi1->identify()), MdcID::wire(digi1->identify()))->Id();
    int gid2 = mdcGeomSvc->Wire(MdcID::layer(digi2->identify()), MdcID::wire(digi2->identify()))->Id();
    return gid1 < gid2;
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * *
StatusCode MdcDumpAlg::initialize()
{
    MsgStream log(msgSvc(), name());
    log << MSG::INFO << "in initialize()" << endmsg;

    /// Get RawDataProviderSvc
    StatusCode sc = service("RawDataProviderSvc", rawDataProviderSvc);
    if (sc.isFailure())
    {
        log << MSG::FATAL << "Could not load RawDataProviderSvc!" << endmsg;
        return StatusCode::FAILURE;
    }

    /// Get MdcCalibFunSvc
    sc = service("MdcCalibFunSvc", mdcCalibFunSvc);
    if (sc.isFailure())
    {
        log << MSG::FATAL << "Could not load MdcCalibFunSvc!" << endmsg;
        return StatusCode::FAILURE;
    }

    /// Get PartPropSvc
    sc = service("PartPropSvc", partPropSvc);
    if (sc.isFailure())
    {
        log << MSG::ERROR << " Could not initialize PartPropSvc" << endmsg;
        return StatusCode::FAILURE;
    }
    particleDataTable = partPropSvc->PDT();

    return StatusCode::SUCCESS;
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * *
StatusCode MdcDumpAlg::execute()
{
    MsgStream log(msgSvc(), name());
    log << MSG::INFO << "in execute()" << endmsg;

    /// Initialize MdcGeomSvc if not already done
    if (isMdcGeomSvcNotInit && initializeMdcGeomSvc() != StatusCode::SUCCESS)
    {
        return StatusCode::FAILURE;
    }

    /// Get MdcTrackUtil
    if (nullptr == mdcTrackUtil)
    {
        mdcTrackUtil = MdcTrackUtil::instance();
    }

    /// Open output file
    if ((0 == (iEvent % maxBatchSize)) && (!openCsvFile()))
    {
        return StatusCode::FAILURE;
    }

    /// Get EventHeader
    SmartDataPtr<Event::EventHeader> eventHeader(eventSvc(), "/Event/EventHeader");
    if (!eventHeader)
    {
        std::cout << "Could not find Event Header" << std::endl;
        return StatusCode::SUCCESS;
    }

    int run = eventHeader->runNumber();
    int evt = eventHeader->eventNumber();
    if (debug)
    {
        std::cout << run << " " << evt << std::endl;
    }

    /// Get event start time
    SmartDataPtr<RecEsTimeCol> recEsTimeCol(eventSvc(), "/Event/Recon/RecEsTimeCol");
    if (!recEsTimeCol || recEsTimeCol->size() == 0)
    {
        return StatusCode::SUCCESS;
    }
    double t0 = 0;
    RecEsTimeCol::iterator itRecEsTimeCol = recEsTimeCol->begin();
    if (recEsTimeCol->end() != itRecEsTimeCol)
    {
        t0 = (*itRecEsTimeCol)->getTest();
    }
    else
    {
        std::cout << "RecEsTimeCol is empty, skip this event" << std::endl;
        return StatusCode::SUCCESS;
    }

    /// Get MC particles
    std::unordered_map<int, std::array<double, 6>> mcParticleMap; // trackIndex vs initial position and momentum map
    SmartDataPtr<Event::McParticleCol> mcParticleCol(eventSvc(), "/Event/MC/McParticleCol");
    if (!mcParticleCol)
    {
        std::cout << "Could not find McParticleCol" << std::endl;
        return StatusCode::SUCCESS;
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

    /// Get MdcMcHitCol
    SmartDataPtr<Event::MdcMcHitCol> mdcMcHitCol(eventSvc(), "/Event/MC/MdcMcHitCol");
    if (!mdcMcHitCol)
    {
        std::cout << "Could not find MdcMcHitCol" << std::endl;
        return StatusCode::SUCCESS;
    }
    std::map<int, const MdcMcHit *> mdcMcHitMap; // global wire id(gid) vs MdcMcHit map
    MdcMcHitCol::iterator iterMcHit = mdcMcHitCol->begin();
    for (; iterMcHit != mdcMcHitCol->end(); iterMcHit++)
    {
        int gid = mdcGeomSvc->Wire(MdcID::layer((*iterMcHit)->identify()), MdcID::wire((*iterMcHit)->identify()))->Id();
        if (mdcMcHitMap[gid] == nullptr || ((*iterMcHit)->getDriftDistance() < mdcMcHitMap[gid]->getDriftDistance()))
        {
            mdcMcHitMap[gid] = (*iterMcHit);
        }
    } // end of loop over MdcMcHitCol

    /// Get turnId Map
    std::map<unsigned int, int> turnIdMap;         // global wire id(gid) vs turnId map
    std::map<unsigned int, float> scaledFltLenMap; // scaled flight length according to one turn's flight length
    mdcTrackUtil->getTurnId(turnIdMap, scaledFltLenMap);

    /// Get MdcDigiCol
    MdcDigiVec mdcDigiVec = rawDataProviderSvc->getMdcDigiVec();
    std::sort(mdcDigiVec.begin(), mdcDigiVec.end(), std::bind(compareDigiId, std::placeholders::_1, std::placeholders::_2, mdcGeomSvc));

    std::map<int, int> old2new;
    int newId = 1;
    for (const MdcDigi *digi : mdcDigiVec)
    {
        int adjustedTrackId = 0; // Adjusted track index for output, 0 is noise, signal starts from 1
        int trackIndex = digi->getTrackIndex();
        int oldId = 0; // 0 for noise, signal start from 1
        if (trackIndex >= 0)
        {
            trackIndex = (trackIndex >= 1000) ? (trackIndex - 1000) : trackIndex;
            int oldId = trackIndex + 1; // Adjust index to start from 1
            auto it = old2new.find(oldId);
            // Add to track index map
            if (it == old2new.end())
            {
                old2new.emplace(oldId, newId);
                ++newId;
            }
            adjustedTrackId = old2new.at(oldId);
        }
        unsigned layer = MdcID::layer(digi->identify());
        unsigned wire = MdcID::wire(digi->identify());
        int gid = mdcGeomSvc->Wire(layer, wire)->Id();
        int sLayer = (int)layer / 4;
        int localLayer = (int)layer % 4;
        double T0Walk = mdcCalibFunSvc->getT0(layer, wire) + mdcCalibFunSvc->getTimeWalk(layer, digi->getChargeChannel());
        double rawDriftTime = RawDataUtil::MdcTime(digi->getTimeChannel()) - t0 - T0Walk;
        double rawDriftDist = mdcCalibFunSvc->driftTimeToDist(rawDriftTime, layer, wire, 0, 0) / 10.; // mm to cm
        int lrCalib = 2;                                                                              // lr unknown
        int adc = digi->getChargeChannel();
        double rawDriftDistErr = 0.1 * mdcCalibFunSvc->getSigma(layer, lrCalib, rawDriftDist * 10., 0, 0, 0., adc); // Calib special resolution mm -> cm
        int turnId = -999;
        if (turnIdMap.find(gid) != turnIdMap.end())
        {
            turnId = turnIdMap[gid];
        }
        float scaledFltLen = -999;
        if (scaledFltLenMap.find(gid) != scaledFltLenMap.end())
        {
            scaledFltLen = scaledFltLenMap[gid];
        }
        HepPoint3D eastP = mdcGeomSvc->Wire(layer, wire)->Backward() / 10.; // east,to cm
        HepPoint3D westP = mdcGeomSvc->Wire(layer, wire)->Forward() / 10.;  // west,to cm
        double middleX = (eastP.x() + westP.x()) / 2.0;
        double middleY = (eastP.y() + westP.y()) / 2.0;

        float PID = -999;
        double posX = -999;
        double posY = -999;
        double posZ = -999;
        double momX = -999;
        double momY = -999;
        double momZ = -999;
        int lrAmbig = -999;
        int charge = -999;
        int isSecondary = 1;
        // get MdcMcHit from hit map
        if (mdcMcHitMap.find(gid) != mdcMcHitMap.end())
        {
            const MdcMcHit *mcHit = mdcMcHitMap[gid];
            PID = mcHit->getCurrentTrackPID();
            isSecondary = mcHit->getIsSecondary();
            if (trackIndex < 0 || isSecondary)
            {
                continue; // skip noise mixed and secondary hits
            }
            lrAmbig = mcHit->getPositionFlag();
            const HepPDT::ParticleData *particle = particleDataTable->particle(fabs(PID));
            if (particle)
            {
                charge = particle->charge() * fabs(PID) / PID;
            }
            else
            {
                std::cout << "particle of PID " << PID << " is not found" << std::endl;
            }
            posX = mcHit->getPositionX() / 10.; // cm
            posY = mcHit->getPositionY() / 10.;
            posZ = mcHit->getPositionZ() / 10.;
            momX = mcHit->getMomentumX() / 1000.; // GeV
            momY = mcHit->getMomentumY() / 1000.;
            momZ = mcHit->getMomentumZ() / 1000.;
        }

        bool isSignal = false; // Flag to indicate if the track is a signal track
        if (trackIndex >= 0 && (0 == isSecondary))
        {
            isSignal = true;
        }

        double initialPosX = -999;
        double initialPosY = -999;
        double initialPosZ = -999;
        double initialMomX = -999;
        double initialMomY = -999;
        double initialMomZ = -999;
        if ((mcParticleMap.find(trackIndex) != mcParticleMap.end()) && isSignal)
        {
            initialPosX = mcParticleMap[trackIndex][0];
            initialPosY = mcParticleMap[trackIndex][1];
            initialPosZ = mcParticleMap[trackIndex][2];
            initialMomX = mcParticleMap[trackIndex][3];
            initialMomY = mcParticleMap[trackIndex][4];
            initialMomZ = mcParticleMap[trackIndex][5];
        }

        csvFile
            << run << ","
            << evt << ","
            << adjustedTrackId << ","
            << gid << ","
            << layer << ","
            << wire << ","
            << localLayer << ","
            << sLayer << ","
            << rawDriftDist << ","
            << rawDriftDistErr << ","
            << middleX << ","
            << middleY << ","
            << isSignal << ","
            << PID << ","
            << charge << ","
            << turnId << ","
            << scaledFltLen << ","
            << lrAmbig << ","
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

    iEvent++;
    return StatusCode::SUCCESS;
}

/// open csv file
bool MdcDumpAlg::openCsvFile()
{
    MsgStream log(msgSvc(), name());
    /// Close output file and open a new one
    if (csvFile.is_open())
    {
        csvFile.close();
    }

    stringstream fName("");
    string temp = csvFileName.substr(0, csvFileName.rfind("."));
    fName << temp << "_" << iFile << ".csv";
    csvFile.open(fName.str().c_str(), ios::out);
    if (!csvFile.is_open())
    {
        std::cout << "failed to open " << csvFileName << std::endl;
        return false;
    }
    else
    {
        std::cout << "open new file:" << fName.str() << std::endl;
        std::cout << "iEvent " << iEvent << " maxBatchSize " << maxBatchSize << std::endl;
    }

    csvFile << "run,event,trackIndex,gid,layer,wire,localLayer,sLayer,rawDriftDist,rawDriftDistErr,middleX,middleY,"
            << "isSignal,PID,charge,turnId,scaledFltLen,lrAmbig,"
            << "posX,posY,posZ,momX,momY,momZ,initialPosX,initialPosY,initialPosZ,initialMomX,initialMomY,initialMomZ" << std::endl;

    iFile++;
    return true;
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * *
StatusCode MdcDumpAlg::finalize()
{
    MsgStream log(msgSvc(), name());
    log << MSG::INFO << "in finalize()" << endmsg;

    /// Close output file
    if (csvFile.is_open())
    {
        csvFile.close();
    }

    return StatusCode::SUCCESS;
}

StatusCode MdcDumpAlg::initializeMdcGeomSvc()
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
