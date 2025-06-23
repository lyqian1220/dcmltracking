//
// ********************************************************************
// * License and Disclaimer                                           *
// *                                                                  *
// * The  Geant4 software  is  copyright of the Copyright Holders  of *
// * the Geant4 Collaboration.  It is provided  under  the terms  and *
// * conditions of the Geant4 Software License,  included in the file *
// * LICENSE and available at  http://cern.ch/geant4/license .  These *
// * include a list of copyright holders.                             *
// *                                                                  *
// * Neither the authors of this software system, nor their employing *
// * institutes,nor the agencies providing financial support for this *
// * work  make  any representation or  warranty, express or implied, *
// * regarding  this  software system or assume any liability for its *
// * use.  Please see the license in the file  LICENSE  and URL above *
// * for the full disclaimer and the limitation of liability.         *
// *                                                                  *
// * This  code  implementation is the result of  the  scientific and *
// * technical work of the GEANT4 collaboration.                      *
// * By using,  copying,  modifying or  distributing the software (or *
// * any work based  on the software)  you  agree  to acknowledge its *
// * use  in  resulting  scientific  publications,  and indicate your *
// * acceptance of all terms of the Geant4 Software license.          *
// ********************************************************************
//
// $Id: BesActionInitializer.hh,v 1.1 2022/01/24 23:47:17 dengzy Exp $
// GEANT4 tag $Name: BesSim-00-01-30 $
//
//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......
//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

#ifndef BesActionInitializer_h
#define BesActionInitializer_h 1

#include <vector>

#include "G4VUserActionInitialization.hh"
#include "globals.hh"

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

class BesActionInitializer : public G4VUserActionInitialization {
public:
  BesActionInitializer();
  ~BesActionInitializer() { ; };

  void Build() const;
  void BuildForMaster() const;

  void SetAsciiFlag( std::string flag ) { m_asciiFlag = flag; }
  void SetAsciiFile( std::string file ) { m_asciiFile = file; }
  void SetRootFlag( G4bool flag ) { m_rootFlag = flag; }
  void SetRootFile( std::string file ) { m_rootFile = file; }
  void SetTuningFile( std::vector<std::string> file ) { m_tuningFile = file; }
  void SetTDSFlag( G4bool flag ) { m_TDSFlag = flag; }
  void SetBesGenActionFlag( G4bool flag ) { m_besGenActionFlag = flag; }

private:
  std::string              m_asciiFlag;
  std::string              m_asciiFile;
  G4bool                   m_rootFlag;
  std::string              m_rootFile;
  std::vector<std::string> m_tuningFile;
  G4bool                   m_TDSFlag;
  G4bool                   m_besGenActionFlag;
};

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

#endif
