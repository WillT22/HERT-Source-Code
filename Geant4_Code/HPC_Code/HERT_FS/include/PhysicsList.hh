#ifndef PhysicsList_h
#define PhysicsList_h 1

#include "QGSP_BIC_HP.hh"
#include "globals.hh"

// Inherit directly from the QGSP_BIC_HP base class
class PhysicsList : public QGSP_BIC_HP 
{
public:
    PhysicsList();
    virtual ~PhysicsList();

    virtual void SetCuts();
    void AddPhysicsList(const G4String& name);
};

#endif