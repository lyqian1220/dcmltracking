//-------------------------------------------------------------
// Dump all the properties in MCParticle, MdcMcHit and MdcDigi
//-------------------------------------------------------------
#include "GaudiKernel/Algorithm.h"
#include <fstream>
#include <string>

class IMdcGeomSvc;
class IMdcCalibFunSvc;
class IRawDataProviderSvc;
class IPartPropSvc;
class MdcTrackUtil;

namespace HepPDT {
    class ParticleDataTable;
}

class MdcDumpAlg : public Algorithm
{
public:
    MdcDumpAlg(const std::string &name, ISvcLocator *pSvcLocator);
    StatusCode initialize();
    StatusCode execute();
    StatusCode finalize();

private:
    StatusCode initializeMdcGeomSvc();
    bool openCsvFile();

    // Services
    MdcTrackUtil *m_mdcTrackUtil;
    IMdcGeomSvc *mdcGeomSvc;
    IMdcCalibFunSvc *m_mdcCalibFunSvc;
    IRawDataProviderSvc *m_rawDataProviderSvc;
    IPartPropSvc *m_partPropSvc;
    HepPDT::ParticleDataTable *m_particleDataTable;

    bool isMdcGeomSvcNotInit{true}; // Flag to check if MdcGeomSvc is initialized
    std::string m_csvFileName; // output file name
    std::ofstream m_csvFile;   // output file stream
    int m_iEvent{0};           // current event sequence number
    int m_iFile{0};            // current file sequence number
    int m_maxBatchSize{50000}; // max number of events in one file
    int m_debug{0};
};
