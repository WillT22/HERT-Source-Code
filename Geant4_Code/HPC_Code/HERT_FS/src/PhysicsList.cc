#include "PhysicsList.hh"
#include "G4SystemOfUnits.hh"

// EM options for replacement
#include "G4EmStandardPhysics_option1.hh"
#include "G4EmStandardPhysics_option2.hh"
#include "G4EmStandardPhysics_option4.hh"

// Additional physics modules
#include "G4RadioactiveDecayPhysics.hh"
#include "G4IonBinaryCascadePhysics.hh"

PhysicsList::PhysicsList() : QGSP_BIC_HP()
{
    // The base class QGSP_BIC_HP automatically registers:
    // G4DecayPhysics, G4EmExtraPhysics, G4HadronElasticPhysicsHP, 
    // G4StoppingPhysics, G4HadronPhysicsQGSP_BIC_HP, and G4NeutronTrackingCut.

    // 1. Replace standard EM physics with high-precision Option 4
    ReplacePhysics(new G4EmStandardPhysics_option4());

    // 2. Replace default ion physics with Binary Cascade for SEP heavy ions
    ReplacePhysics(new G4IonBinaryCascadePhysics());

    // 3. Register radioactive decay (required for your Sr-90 laboratory calibration)
    RegisterPhysics(new G4RadioactiveDecayPhysics());
}

PhysicsList::~PhysicsList()
{
    // Left completely empty. 
    // QGSP_BIC_HP and G4VModularPhysicsList automatically delete all registered modules.
}

void PhysicsList::SetCuts()
{
    // Suppress verbosity during cut assignment          
    G4int temp = GetVerboseLevel();                                                
    SetVerboseLevel(0);                                                            
    
    // Set proton cut to 0 to ensure all secondary recoil protons are tracked
    SetCutValue(0.0, "proton");

    // Set electron, positron, and gamma cuts to 10 micrometers (0.01 mm).
    SetCutValue(0.01 * mm, "electron");
    SetCutValue(0.01 * mm, "e+");
    SetCutValue(0.01 * mm, "gamma");

    // Restore original verbosity level
    SetVerboseLevel(temp);  
}