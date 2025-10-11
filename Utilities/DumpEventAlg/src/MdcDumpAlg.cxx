#include "MdcDumpAlg.h"
#include "EventModel/EventHeader.h"
#include "EvTimeEvent/RecEsTime.h"
#include "GaudiKernel/Algorithm.h"
#include "GaudiKernel/Bootstrap.h"
#include "GaudiKernel/IDataProviderSvc.h"
#include "GaudiKernel/IDataManagerSvc.h"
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
    declareProperty("minHits", minHits = 6); // <6 cannot form a track
    declareProperty("motherParticleList", motherParticleList);
    declareProperty("targetProcess", targetProcess);
    declareProperty("isFilter", isFilter = true);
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
        std::cout << "RUN: " << run << " EVT: " << evt << std::endl;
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
    std::unordered_map<int, int> motherMap;         // trackIndex vs mother McParticle map
    SmartDataPtr<Event::McParticleCol> mcParticleCol(eventSvc(), "/Event/MC/McParticleCol");
    if (!mcParticleCol)
    {
        std::cout << "Could not find McParticleCol" << std::endl;
        return StatusCode::SUCCESS;
    }

    if (debug) std::cout << "=====Mother info=====" << std::endl;
    Event::McParticleCol::iterator iterMc = mcParticleCol->begin();
    for (; iterMc != mcParticleCol->end(); iterMc++)
    {   
        int truthID = (*iterMc)->trackIndex() % 10000;
        mcParticleMap[truthID] = {
            (*iterMc)->initialPosition().x(),
            (*iterMc)->initialPosition().y(),
            (*iterMc)->initialPosition().z(),
            (*iterMc)->initialFourMomentum().x(),
            (*iterMc)->initialFourMomentum().y(),
            (*iterMc)->initialFourMomentum().z(),};

        int motherPID = -1;
        if(!(*iterMc)->primaryParticle())
        {
            motherPID = (*iterMc)->mother().particleProperty();
        }
        if (debug) std::cout << "truthID: " << truthID << ", pid: " << motherPID << std::endl;
        motherMap[truthID] = motherPID;
    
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

    // sort MdcDigiVec by gid
    MdcTrackUtil::instance()->sortMdcDigiVec(mdcDigiVec);

    MdcDigiCol* newDigiCol = new MdcDigiCol;
    for (const MdcDigi* digi : mdcDigiVec) {
        if (digi != nullptr) {  
            MdcDigi* newDigi = new MdcDigi(digi->identify(), digi->getTimeChannel(), digi->getChargeChannel());
            newDigi->setTrackIndex(digi->getTrackIndex());
            newDigi->setOverflow(digi->getOverflow());
            newDigiCol->push_back(newDigi);
        }
    }
    
    trackStatsMap.clear();
    MdcDigiCol::const_iterator digi;
    for (digi = newDigiCol->begin(); digi != newDigiCol->end(); ++digi)
    {
        int trackIndex = (*digi)->getTrackIndex();
        if(trackIndex < 0) continue; // skip noise mixed hits
        unsigned layer = MdcID::layer((*digi)->identify());
        unsigned wire = MdcID::wire((*digi)->identify());
        int gid = mdcGeomSvc->Wire(layer, wire)->Id();
        std::string digiProcess = "0";
        if (mdcMcHitMap.find(gid) != mdcMcHitMap.end())
        {
            const MdcMcHit *mcHit = mdcMcHitMap[gid];
            digiProcess = mcHit->getCreatorProcess();
        }

        int trackID = trackIndex / 10000;
        int truthID = trackIndex % 10000;
        std::tuple<int, int> idTuple = {truthID, trackID};

        int motherPID = 0;
        if (motherMap.find(truthID) != motherMap.end())
        {
            motherPID = motherMap[truthID];
        }
        
        trackStatsMap[idTuple].nhits++;               // Increment total count
        trackStatsMap[idTuple].nlayers.insert(layer);  // Add layer to set (auto-de-duplicates)
        trackStatsMap[idTuple].mother = motherPID; // Store the mother PID for this truthID
        trackStatsMap[idTuple].process = digiProcess;     // Store the process (last one encountered)

    }

    if (debug) {
        std::cout << "=====Track statistics=====" << std::endl;
        std::cout << "truthID\t trackID\t    nhits\t nlayers\t motherPID\t process\n";
        for (const auto& entry : trackStatsMap) {
            // Extract IDs from the tuple key
            int truthID = std::get<0>(entry.first);
            int trackID = std::get<1>(entry.first);
            
            // Get statistics for this entry
            const TrackStatistics& stats = entry.second;

            // Print formatted results
            std::cout << truthID << "\t " 
                    << trackID << ":   " 
                    << stats.nhits << "\t" 
                    << stats.nlayers.size() << "\t"
                    << stats.mother << "\t"
                    << stats.process << "\n";
        }
    }

    bool skipEvent = false;
    std::set<std::tuple<int, int>> noiseTracks;
    for (const auto& entry : trackStatsMap) {
        const auto& idTuple = entry.first;
        const auto& stats = entry.second;
        
        if (stats.nhits < 6 || stats.nlayers.size() < 6) {
            noiseTracks.insert(idTuple); // 标记为噪声track
        }
    }

    if (debug && !noiseTracks.empty()) {
        std::cout << "Noise tracks (nhits < 6 or layers < 6):" << std::endl;
        for (const auto& idTuple : noiseTracks) {
            int truthID = std::get<0>(idTuple);
            int trackID = std::get<1>(idTuple);
            std::cout << "  truthID: " << truthID << ", trackID: " << trackID << std::endl;
        }
    }

    for (const auto& entry : trackStatsMap) {
        const auto& idTuple = entry.first;
        const auto& stats = entry.second;
        
        if (noiseTracks.count(idTuple)) {
            continue;
        }

        auto itMother = std::find(motherParticleList.begin(), motherParticleList.end(), stats.mother);
        if (itMother == motherParticleList.end()) {
            if (debug){
                cout << "truthID: " << std::get<0>(idTuple) << " (mother no matched) skipped!!!" << endl;
            }
            skipEvent = true;
            if(debug) cout << "1Event skipped!!! for " << run << ", " << evt << endl;
            setFilterPassed(false);
            break;
        }

        auto itProcess = std::find(targetProcess.begin(), targetProcess.end(), stats.process);
        if (itProcess == targetProcess.end()) {
            if (debug){
                cout << "truthID: " << std::get<0>(idTuple) << " (process no matched) skipped!!!" << endl;
            }
            skipEvent = true;
            if(debug) cout << "2Event skipped!!! for " << run << ", " << evt << endl;
            setFilterPassed(false);
            break;
        }
        
    }
    if (isFilter && skipEvent) {
        cout << "3Event skipped!!! for " << run << ", " << evt << endl;
        return StatusCode::SUCCESS;
    }

    /// Open output file
    if ((0 == (iEvent % maxBatchSize)) && (!openCsvFile()))
    {
        return StatusCode::FAILURE;
    }
    
    std::map<int, int> old2new;
    int newId = 1;

    // MdcDigiVec::const_iterator Digi;
    // for (Digi = mdcDigiVec.begin(); Digi != mdcDigiVec.end(); Digi++)
    int nDigi = 0;
    MdcDigiCol::const_iterator Digi;  // MdcDigiCol的const迭代器
    for (Digi = newDigiCol->begin(); Digi != newDigiCol->end(); ++Digi)
    {
        bool isMarkedNoise = false;
        int truthID = -1;
        int trackID = -1;
        int trackIndex = (*Digi)->getTrackIndex();
        if (debug) cout << "===trackIndex===  " << trackIndex << endl;

        if (trackIndex > 0) {
            trackID = trackIndex / 10000;
            truthID = trackIndex % 10000;
            if (debug) cout << "truthID: " << truthID << ", trackID: " << trackID << endl;

            if (isFilter) {
                std::tuple<int, int> idTuple = {truthID, trackID};
                if (noiseTracks.count(idTuple))
                {
                    isMarkedNoise = true;
                    (*Digi)->setTrackIndex( -1 * trackIndex );
                    if (debug && trackIndex != (*Digi)->getTrackIndex()) cout <<(*Digi)->getTrackIndex() << " is marked as noise mixed hit." << endl;
                    
                }
            }  
        }

        int adjustedTrackId = 0; // Adjusted track index for output, 0 is noise, signal starts from 1
        int oldId = 0; // 0 for noise, signal start from 1
        if (trackID != -1)
        {   
            if ((!isMarkedNoise && isFilter)||(!isFilter))
            {   
                oldId = trackID + 1; // Adjust index to start from 1
                auto it = old2new.find(oldId);
                // Add to track index map
                if (it == old2new.end())
                {
                    old2new.emplace(oldId, newId);
                    ++newId;
                }
                adjustedTrackId = old2new.at(oldId);
            } 
            
        }

        unsigned layer = MdcID::layer((*Digi)->identify());
        unsigned wire = MdcID::wire((*Digi)->identify());
        int gid = mdcGeomSvc->Wire(layer, wire)->Id();
        int sLayer = (int)layer / 4;
        int localLayer = (int)layer % 4;
        double T0Walk = mdcCalibFunSvc->getT0(layer, wire) + mdcCalibFunSvc->getTimeWalk(layer, (*Digi)->getChargeChannel());
        double rawDriftTime = RawDataUtil::MdcTime((*Digi)->getTimeChannel()) - t0 - T0Walk;
        double rawDriftDist = mdcCalibFunSvc->driftTimeToDist(rawDriftTime, layer, wire, 0, 0) / 10.; // mm to cm
        int lrCalib = 2;                                                                              // lr unknown
        int adc = (*Digi)->getChargeChannel();
        double rawDriftDistErr = 0.1 * mdcCalibFunSvc->getSigma(layer, lrCalib, rawDriftDist * 10., 0, 0, 0., adc); // Calib special resolution mm -> cm
        int turnId = 0;
        if (turnIdMap.find(gid) != turnIdMap.end())
        {
            turnId = turnIdMap[gid];
        }
        float scaledFltLen = 0;
        if (scaledFltLenMap.find(gid) != scaledFltLenMap.end())
        {
            scaledFltLen = scaledFltLenMap[gid];
        }
        HepPoint3D eastP = mdcGeomSvc->Wire(layer, wire)->Backward() / 10.; // east,to cm
        HepPoint3D westP = mdcGeomSvc->Wire(layer, wire)->Forward() / 10.;  // west,to cm
        double middleX = (eastP.x() + westP.x()) / 2.0;
        double middleY = (eastP.y() + westP.y()) / 2.0;
        if( fabs(middleX)<1e-6 ) middleX = 0.;
        if( fabs(middleY)<1e-6 ) middleY = 0.;
        double posX = 0;
        double posY = 0;
        double posZ = 0;
        double momX = 0;
        double momY = 0;
        double momZ = 0;
        int lrAmbig = 0;
        int charge = 0;
        std::string process = "0";

        // get MdcMcHit from hit map
        int PID=0;
        if (mdcMcHitMap.find(gid) != mdcMcHitMap.end())
        {
            const MdcMcHit *mcHit = mdcMcHitMap[gid];
            process = mcHit->getCreatorProcess();

            if (trackID == -1)
            {
                continue; // skip noise mixed and secondary hits
            }
            PID = mcHit->getCurrentTrackPID();
            lrAmbig = mcHit->getPositionFlag();
            
            if (lrAmbig==0) lrAmbig = -1;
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
        if (adjustedTrackId > 0) isSignal = true;

        double initialPosX = 0;
        double initialPosY = 0;
        double initialPosZ = 0;
        double initialMomX = 0;
        double initialMomY = 0;
        double initialMomZ = 0;

        if ((mcParticleMap.find(truthID) != mcParticleMap.end()) && isSignal)
        {
            initialPosX = mcParticleMap[truthID][0];
            initialPosY = mcParticleMap[truthID][1];
            initialPosZ = mcParticleMap[truthID][2];
            initialMomX = mcParticleMap[truthID][3];
            initialMomY = mcParticleMap[truthID][4];
            initialMomZ = mcParticleMap[truthID][5];
        }

        int motherPID =0;
        if (motherMap.find(truthID) != motherMap.end())
        {
            motherPID = motherMap[truthID];
        }
        
        if (isMarkedNoise){
            PID =0;
            charge =0;
            lrAmbig =0;
            posX =0;
            posY =0;
            posZ =0;
            momX =0;
            momY =0;
            momZ =0;
            
        }

        if (debug) {
            csvFile << run << "," << evt << ","
                    << truthID << "," << trackID << ",";
        } else {
            csvFile << run << "," << evt << ",";
        }
        
        csvFile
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
            << initialMomZ << ",";

        if (debug) {
            csvFile << process << "," << motherPID << ",";
        }

        csvFile << endl;
        nDigi++;
            
    }
    
    DataObject* aDigiCol;
    SmartIF<IDataManagerSvc> dataManSvc( eventSvc() );
    eventSvc()->findObject( "/Event/Digi/MdcDigiCol", aDigiCol );
    if ( aDigiCol )
    {
      dataManSvc->clearSubTree( "/Event/Digi/MdcDigiCol" );
      eventSvc()->unregisterObject( "/Event/Digi/MdcDigiCol" );
    }

    StatusCode sc  = eventSvc()->registerObject( EventModel::Digi::MdcDigiCol, newDigiCol );
    if ( !sc.isSuccess() )
    {
      log << MSG::FATAL << " Could not register collection" << endmsg;
      return StatusCode::FAILURE;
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
    // check
    if (debug) {
        csvFile << "run,event,truthID,trackID,trackIndex,gid,layer,wire,localLayer,sLayer,rawDriftDist,rawDriftDistErr,middleX,middleY,"
                << "isSignal,PID,charge,turnId,scaledFltLen,lrAmbig,"
                << "posX,posY,posZ,momX,momY,momZ,initialPosX,initialPosY,initialPosZ,initialMomX,initialMomY,initialMomZ,process,motherPID" << std::endl;
    } else {
        csvFile << "run,event,trackIndex,gid,layer,wire,localLayer,sLayer,rawDriftDist,rawDriftDistErr,middleX,middleY,"
                << "isSignal,PID,charge,turnId,scaledFltLen,lrAmbig,"
                << "posX,posY,posZ,momX,momY,momZ,initialPosX,initialPosY,initialPosZ,initialMomX,initialMomY,initialMomZ" << std::endl;
    }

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
    cout << "Total " << iEvent << " events processed." << endl;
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
