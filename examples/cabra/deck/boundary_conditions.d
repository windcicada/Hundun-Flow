version 1;
patch hot_coflow
{
  kind inlet;
  type fixedVelocityInlet;
  enabled true;
  allowEmpty false;
  priority 10;
  selector
  {
    source physicalBoundary;
    side south;
    markers (-1);
    region cylinderRing;
    axis x;
    center (0 0);
    radiusRange (0.002285 1e+20);
    axialCoordinate x;
    axialRange (-1e20 1e20);
  }
  targetMarker -1;
  writePressureGhost false;
  U fixedValue (3.5 0 0);
  T fixedValue 1045.0;
  p fixedValue 101325;
  composition volumeFraction
  {
    H2 0.0003;
    O2 0.1474;
    N2 0.7534;
    H2O 0.0989;
    normalize true;
  }
}
patch hydrogen_jet
{
  kind inlet;
  type fixedVelocityInlet;
  enabled true;
  allowEmpty false;
  priority 20;
  selector
  {
    source physicalBoundary;
    side south;
    markers (-1);
    region cylinderRing;
    axis x;
    center (0 0);
    radiusRange (0 0.002285);
    axialCoordinate x;
    axialRange (-1e20 1e20);
  }
  targetMarker -1;
  writePressureGhost false;
  U fixedValue (107.0 0 0);
  T fixedValue 305.0;
  p fixedValue 101325;
  composition volumeFraction
  {
    H2 0.2537;
    O2 0.0021;
    N2 0.7427;
    H2O 0.0015;
    normalize true;
  }
}
patch v88_exit
{
  kind outlet;
  type legacyNSCBCOutlet;
  enabled true;
  allowEmpty false;
  priority 60;
  selector
  {
    source physicalBoundary;
    side north;
    markers (-2 -60);
    region all;
  }
  targetMarker -60;
  p fixedValue 101325;
  T fixedValue 1045.0;
  relaxationSigma 0.28;
  characteristicLength 0.096;
  pressureRampSteps 0;
}
patch v88_side_slip
{
  kind boundaryMap;
  type legacySide;
  enabled true;
  allowEmpty false;
  priority 70;
  selector
  {
    source physicalBoundary;
    side all;
    markers (-4 -5 -3 -6);
    region box;
    bounds (-1e20 0.0045699998736381531 -1e20 1e20 -1e20 1e20);
  }
  targetMarker -3;
}
patch v88_side_pressure
{
  kind boundaryMap;
  type legacySide;
  enabled true;
  allowEmpty false;
  priority 80;
  selector
  {
    source physicalBoundary;
    side all;
    markers (-4 -5 -3 -6);
    region box;
    bounds (0.0045699998736381531 1e20 -1e20 1e20 -1e20 1e20);
  }
  targetMarker -6;
}
