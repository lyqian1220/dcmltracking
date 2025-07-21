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
// $Id: BesActionInitializer.cc,v 1.1 2022/01/24 23:47:17 dengzy Exp $
// GEANT4 tag $Name: BesSim-00-01-30 $
//
//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......
//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

#include "BesActionInitializer.hh"
#include "BesEventAction.hh"
#include "BesRunAction.hh"
#include "BesSteppingAction.hh"
#include "BesTrackingAction.hh"
#include "GenSim/BesPrimaryGeneratorAction.hh"

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

BesActionInitializer::BesActionInitializer() : G4VUserActionInitialization() { ; }

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

void BesActionInitializer::Build() const {
  if ( m_besGenActionFlag ) SetUserAction( new BesPrimaryGeneratorAction() );
  BesRunAction*   runAction   = new BesRunAction();
  BesEventAction* eventAction = new BesEventAction( runAction );
  runAction->SetTDSFlag( m_TDSFlag );
  runAction->SetAsciiFlag( m_asciiFlag );
  runAction->SetAsciiFile( m_asciiFile );
  runAction->SetRootFlag( m_rootFlag );
  runAction->SetRootFile( m_rootFile );
  /*std::vector<std::string>::iterator pd;
  for (pd = m_tuningFile.begin(); pd != m_tuningFile.end(); pd++){
    std::cout << "tuning File: " << *pd << std::endl;
  }*/
  runAction->SetTuningFile( m_tuningFile );

  SetUserAction( runAction );
  SetUserAction( eventAction );
  SetUserAction( new BesSteppingAction() );
  SetUserAction( new BesTrackingAction( runAction ) );
  // SetUserAction(new BesStackingAction());
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

void BesActionInitializer::BuildForMaster() const {
  // Run action in the master
  SetUserAction( new BesRunAction() );
}
