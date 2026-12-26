version 1;
patch pilot_outer
{
  kind inlet;
  type fixedVelocityInlet;
  writePressureGhost false;
  enabled true;
  allowEmpty false;
  priority 10;
  selector
  {
    source externalBoundary;
    side south;
    marker any;
    region cylinderRing;
    axis x;
    center (0 0);
    radiusRange (0.00075 1e+20);
    axialCoordinate x;
    axialRange (-1e20 1e20);
  }
  targetMarker -1;
  U fixedValue (1.8 0 0);
  T fixedValue 1800.0;
  p fixedValue 101325;
  composition volumeFraction
  {
    CO2 0.08633;
    H2O 0.17266;
    N2 0.72183;
    O2 0.01918;
    normalize true;
  }
}
patch premixed_jet
{
  kind inlet;
  type fixedVelocityInlet;
  writePressureGhost false;
  enabled true;
  allowEmpty false;
  priority 20;
  selector
  {
    source externalBoundary;
    side south;
    marker any;
    region cylinderRing;
    axis x;
    center (0 0);
    radiusRange (0 0.00075);
    axialCoordinate x;
    axialRange (-1e20 1e20);
  }
  targetMarker -1;
  U expression (" 110*1.2245*max(1-r/0.00075,0)^0.142857142857" " 0" " 0");
  T fixedValue 298.15;
  p fixedValue 101325;
  composition volumeFraction
  {
    CH4 0.06846;
    O2 0.19558;
    N2 0.73596;
    normalize true;
  }
}
patch exit_plane
{
  kind outlet;
  type relaxedPressureOutlet;
  enabled true;
  allowEmpty false;
  priority 30;
  selector
  {
    source externalBoundary;
    side north;
    marker any;
  }
  targetMarker -60;
  p fixedValue 101325;
  T fixedValue 1800;
  relaxationSigma 0.28;
  characteristicLength 0.005266;
  pressureRampSteps 0;
  backflow
  {
    normalFraction 1;
    tangentialDamping 1;
    scalarBlend 0;
  }
}
patch outer_slip
{
 kind wall;
 type slipWall;
 enabled true;
 allowEmpty false;
 priority 40;
 selector
 {
  source externalBoundary;
  side left;
  marker -5;
 }
 targetMarker -3;
}
