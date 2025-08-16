////---------------------------------------------------------------------------//
////Description: Read machine learning output to do fit
////Author: Liyan Qian <qianly@ihep.ac.cn>
////Created: 4.28.2025
////Modified:
////Comment:
//
#include "MLTrackReader.h"
#include "EventModel/EventModel.h"
#include "EventModel/EventHeader.h"
#include "GaudiKernel/Bootstrap.h"
#include "GaudiKernel/IDataManagerSvc.h"
#include "GaudiKernel/IDataProviderSvc.h"
#include "GaudiKernel/ISvcLocator.h"
#include "GaudiKernel/MsgStream.h"
#include "GaudiKernel/RegistryEntry.h"
#include "GaudiKernel/SmartDataPtr.h"
#include "Identifier/MdcID.h"
#include "Identifier/Identifier.h"
#include "MdcGeomSvc/IMdcGeomSvc.h"
#include "MdcRecEvent/RecMdcHit.h"
#include "MdcRecEvent/RecMdcTrack.h"
#include "RawDataProviderSvc/IRawDataProviderSvc.h"
#include "ReconEvent/ReconEvent.h"
#include "VertexFit/Helix.h"

#include "TVector3.h"

#include <fstream>

DECLARE_COMPONENT(MLTrackReader)

MLTrackReader::MLTrackReader(const std::string &name, ISvcLocator *pSvcLocator) : MLTrackingAlgBase(name, pSvcLocator)
{
    declareProperty("mlTrackFile", mlTrackFile = "results.csv");
    declareProperty("mlHitsFile", mlHitsFile = "hits.csv");
    declareProperty("evtMax", evtMax = 10000);
    declareProperty("debug", debug = false);
}

StatusCode MLTrackReader::initialize()
{
    MsgStream log(msgSvc(), name());
    log << MSG::INFO << "MLTrackReader initialize()" << endmsg;

    /// Initialize MLTrackingAlgBase
    if (MLTrackingAlgBase::initialize() != StatusCode::SUCCESS)
    {
        return StatusCode::FAILURE;
    }

    /// Read ML tracks
    readTracksFromCSV(mlTrackFile);

    /// Read ML hits
    readHitsFromCSV(mlHitsFile);

    return StatusCode::SUCCESS;
}

StatusCode MLTrackReader::finalize()
{
    MsgStream log(msgSvc(), name());
    log << MSG::INFO << "MLTrackReader finalize()" << endmsg;

    /// Finalize MLTrackingAlgBase
    if (MLTrackingAlgBase::finalize() != StatusCode::SUCCESS)
    {
        return StatusCode::FAILURE;
    }

    return StatusCode::SUCCESS;
}

StatusCode MLTrackReader::execute()
{
    StatusCode sc;
    MsgStream log(msgSvc(), name());
    log << MSG::INFO << "MLTrackReader execute() " << iEvent << endmsg;

    if (iEvent > evtMax)
    {
        log << MSG::INFO << "MLTrackReader reach the max number " << iEvent << ", return successfully!" << endmsg;
        return StatusCode::FAILURE;
    }

    /// Execute MLTrackingAlgBase
    if (MLTrackingAlgBase::execute() != StatusCode::SUCCESS)
    {
        return StatusCode::FAILURE;
    }

    std::pair<int, int> evt_label(abs(eventHeader->runNumber()), eventHeader->eventNumber());
    std::cout << "MLTrackReader - Processing event (Run: "
      << evt_label.first << ", Event: " << evt_label.second << ")." << std::endl;
    trackMapIter = trackMap.find(evt_label);
    hitsMapIter = hitsMap.find(evt_label);

    if (debug)
    {
        MdcDigiVec mdcDigiVec = rawDataProviderSvc->getMdcDigiVec();
        MdcDigiVec::iterator iter = mdcDigiVec.begin();
        for (; iter != mdcDigiVec.end(); iter++)
        {
            MdcDigi *mdcDigi = (*iter);
            unsigned layer = MdcID::layer(mdcDigi->identify());
            unsigned cell = MdcID::wire(mdcDigi->identify());
            int gid = mdcGeomSvc->Wire(layer, cell)->Id();
            int superLayer = layer / 4;
            int localLayer = layer % 4;
            Identifier mdcId = MdcID::wire_id(layer, cell);
            std::cout << "mdcDigi gid:" << gid << " layer:" << layer << " cell:" << cell << " mdcId:" << mdcId.get_value() << " superLayer:" << superLayer << " localLayer:" << localLayer << std::endl;
        }
    }
    
    /// Check if the current event exists in the maps
    if (trackMapIter == trackMap.end() || hitsMapIter == hitsMap.end())
    {   
        if (iEvent < evtMax)
        {
            std::cout << "MLTrackReader execute() - Event not found in maps (Run: "
              << evt_label.first << ", Event: " << evt_label.second << "). Skipping..."
              << std::endl;
            return StatusCode::SUCCESS;
        }
        std::cerr << "MLTrackReader execute() - No more events to process." << std::endl;
        return StatusCode::SUCCESS;
    }

    /// Store tracks to RecMdcTrackCol
    storeTracks();
    ++iEvent;
    return StatusCode::SUCCESS;
}

void MLTrackReader::readTracksFromCSV(const std::string fileName)
{
    std::ifstream file(fileName);
    if (!file.is_open())
    {
        std::cerr << "Error opening file: " << fileName << std::endl;
        exit(1);
    }

    std::string line;
    std::getline(file, line); // skip header

    // Parse each line of the CSV file
    while (std::getline(file, line))
    {
        std::istringstream iss(line);
        std::string cell;

        // Parse each field
        try
        {
            std::vector<std::string> row;
            while (std::getline(iss, cell, ','))
            {
                row.push_back(cell);
            }

            // data: event,t_run,t_event,t_particle,rec_trackIndex,purity,efficiency,nHitsRecOnMcParticle,nHitsOnMcParticle,allHitsRec,track,beta_sel,momx,momy,momz,posx,posy,posz,charge

            std::pair<int, int> evt_label(abs(std::stoi(row[1])), std::stoi(row[2]));

            int recTrackId = std::stoi(row[10]);
            Track track;
            track.recTrackId = recTrackId;
            track.nHits = std::stoi(row[9]);// nHits
            track.centerX = 0;
            track.centerY = 0;
            track.centerZ = 0;
            track.momX = std::stod(row[12]);// momX
            track.momY = std::stod(row[13]);// momY
            track.momZ = std::stod(row[14]);// momZ
            track.posX = std::stod(row[15]);// posX
            track.posY = std::stod(row[16]);// posY
            track.posZ = std::stod(row[17]);// posZ
            track.charge = std::stod(row[18]) > 0.5 ? 1 : -1; // charge
            trackMap[evt_label].push_back(track);
        }
        catch (const std::exception &e)
        {
            std::cerr << "readTracksFromCSV - Error parsing line: " << line << "\nError: " << e.what() << std::endl;
            exit(1);
        }
    } // end of while

    // initialize the iterator
    if (trackMap.empty())
    {
        std::cerr << "Error: trackMap is empty!" << std::endl;
        exit(1);
    }

    if (debug > 10)
    {
        std::cout << "===read tracks map===" << std::endl;
        for (auto &outerPair : trackMap)
        {
            // long eventId = outerPair.first;
            const std::pair<int, int>& evt_label = outerPair.first;
            const Tracks &tracks = outerPair.second;

            for (const Track &track : tracks)
            {
                std::cout << "Run: " << evt_label.first << ", Event: " << evt_label.second
                  << ", Track ID: " << track.recTrackId
                  << ", momX=" << track.momX
                  << ", momY=" << track.momY
                  << ", momZ=" << track.momZ
                  << ", posX=" << track.posX
                  << ", posY=" << track.posY
                  << ", posZ=" << track.posZ
                  << ", charge=" << track.charge
                  << std::endl;
            }
        }
    }
}

void MLTrackReader::readHitsFromCSV(const std::string fileName)
{
    std::ifstream file(fileName);
    if (!file.is_open())
    {
        std::cerr << "Error opening file: " << fileName << std::endl;
        exit(1);
    }

    std::string line;
    std::getline(file, line); // skip header

    // Parse each line of the CSV file
    while (std::getline(file, line))
    {
        std::istringstream iss(line);
        std::string cell;

        // Parse each field
        try
        {
            std::vector<std::string> row;
            while (std::getline(iss, cell, ','))
            {
                row.push_back(cell);
            }

            // Data: event,t_run,t_event,t_particle,t_trackIndex,recTrackId,if_cond,p_beta,if_rec,p_momx,p_momy,p_momz,p_posx,p_posy,p_posz,
            // p_charge,t_gid,t_middle_x,t_middle_y,t_rawdriftDist,t_rawD    riftDistErr,t_tdc,p_ccoords_0,p_ccoords_1,p_ccoords_2

            std::pair<int, int> evt_label(abs(std::stoi(row[1])), std::stoi(row[2]));

            if (1 == std::stoi(row[8])) // ifRec == 1
            {
                int recTrackId = std::stoi(row[5]);
                Hit hit = {
                    recTrackId,
                    std::stoi(row[16]), // gid
                    std::stod(row[19]), // driftDist
                    std::stod(row[20]), // driftDistErr
                    std::stod(row[14])  // posZ
                };
                hitsMap[evt_label][recTrackId].push_back(hit);
            }
        }
        catch (const std::exception &e)
        {
            std::cerr << "readHitsFromCSV - Error parsing line: " << line << "\nError: " << e.what() << std::endl;
            exit(1);
        }
    } // end of while

    // initialize the iterator
    if (hitsMap.empty())
    {
        std::cerr << "Error: hitsMap is empty!" << std::endl;
        exit(1);
    }

    if (debug > 10)
    {
        std::cout << "===read hits map===" << std::endl;
        for (auto &outerPair : hitsMap)
        {
            const std::pair<int, int>& evt_label = outerPair.first;
            const std::map<int, Hits> &innerMap = outerPair.second;
            for (auto &innerPair : innerMap)
            {
                int recTrackId = innerPair.first;
                const Hits &hits = innerPair.second;
                for (const Hit &hit : hits)
                {
                    std::cout << "Run: " << evt_label.first << ", Event: " << evt_label.second
                      << ", Track ID: " << recTrackId
                      << ", gid=" << hit.gid
                      << ", driftDist=" << hit.driftDist
                      << ", driftDistErr=" << hit.driftDistErr
                      << ", posZ=" << hit.posZ
                      << std::endl;
                }
            }
        }
    }
} // end of readHitsFromCSV

void MLTrackReader::storeTracks()
{

    // Loop over the tracks in the current event
    for (auto &track : trackMapIter->second)
    {
        track.hits = hitsMapIter->second.find(track.recTrackId)->second;
        storeTrack(track);
    }
} // end of storeTrack