version 1;
patch d60_jet_00
{
  kind inlet;
  type fixedVelocityInlet;
  enabled true;
  allowEmpty true;
  priority 40;
  selector
  {
    source physicalBoundary;
    side south;
    markers (-1);
    region cylinderRing;
    axis x;
    center (0 0);
    radiusRange (0 0.00049968);
    axialCoordinate x;
    axialRange (-1e-10 1e-10);
  }
  targetMarker -1;
  writePressureGhost false;
  U expression (" 62.95+(-820.525136087)*(r-(0))" " 0" " 0");
  T fixedValue 288.15;
  p fixedValue 101325;
  composition volumeFraction
  {
    CH4 0.25;
    O2 0.15664556962025;
    N2 0.59335443037975;
    normalize true;
  }
}
patch d60_jet_01
{
  kind inlet;
  type fixedVelocityInlet;
  enabled true;
  allowEmpty true;
  priority 40;
  selector
  {
    source physicalBoundary;
    side south;
    markers (-1);
    region cylinderRing;
    axis x;
    center (0 0);
    radiusRange (0.00049968 0.00099936);
    axialCoordinate x;
    axialRange (-1e-10 1e-10);
  }
  targetMarker -1;
  writePressureGhost false;
  U expression (" 62.54+(-2361.51136728)*(r-(0.00049968))" " 0" " 0");
  T fixedValue 288.15;
  p fixedValue 101325;
  composition volumeFraction
  {
    CH4 0.25;
    O2 0.15664556962025;
    N2 0.59335443037975;
    normalize true;
  }
}
patch d60_jet_02
{
  kind inlet;
  type fixedVelocityInlet;
  enabled true;
  allowEmpty true;
  priority 40;
  selector
  {
    source physicalBoundary;
    side south;
    markers (-1);
    region cylinderRing;
    axis x;
    center (0 0);
    radiusRange (0.00099936 0.00149976);
    axialCoordinate x;
    axialRange (-1e-10 1e-10);
  }
  targetMarker -1;
  writePressureGhost false;
  U expression (" 61.36+(-4296.5627498)*(r-(0.00099936))" " 0" " 0");
  T fixedValue 288.15;
  p fixedValue 101325;
  composition volumeFraction
  {
    CH4 0.25;
    O2 0.15664556962025;
    N2 0.59335443037975;
    normalize true;
  }
}
patch d60_jet_03
{
  kind inlet;
  type fixedVelocityInlet;
  enabled true;
  allowEmpty true;
  priority 40;
  selector
  {
    source physicalBoundary;
    side south;
    markers (-1);
    region cylinderRing;
    axis x;
    center (0 0);
    radiusRange (0.00149976 0.00199944);
    axialCoordinate x;
    axialRange (-1e-10 1e-10);
  }
  targetMarker -1;
  writePressureGhost false;
  U expression (" 59.21+(-4963.17643292)*(r-(0.00149976))" " 0" " 0");
  T fixedValue 288.15;
  p fixedValue 101325;
  composition volumeFraction
  {
    CH4 0.25;
    O2 0.15664556962025;
    N2 0.59335443037975;
    normalize true;
  }
}
patch d60_jet_04
{
  kind inlet;
  type fixedVelocityInlet;
  enabled true;
  allowEmpty true;
  priority 40;
  selector
  {
    source physicalBoundary;
    side south;
    markers (-1);
    region cylinderRing;
    axis x;
    center (0 0);
    radiusRange (0.00199944 0.00249984);
    axialCoordinate x;
    axialRange (-1e-10 1e-10);
  }
  targetMarker -1;
  writePressureGhost false;
  U expression (" 56.73+(-6774.58033573)*(r-(0.00199944))" " 0" " 0");
  T fixedValue 288.15;
  p fixedValue 101325;
  composition volumeFraction
  {
    CH4 0.25;
    O2 0.15664556962025;
    N2 0.59335443037975;
    normalize true;
  }
}
patch d60_jet_05
{
  kind inlet;
  type fixedVelocityInlet;
  enabled true;
  allowEmpty true;
  priority 40;
  selector
  {
    source physicalBoundary;
    side south;
    markers (-1);
    region cylinderRing;
    axis x;
    center (0 0);
    radiusRange (0.00249984 0.00299952);
    axialCoordinate x;
    axialRange (-1e-10 1e-10);
  }
  targetMarker -1;
  writePressureGhost false;
  U expression (" 53.34+(-9085.81492155)*(r-(0.00249984))" " 0" " 0");
  T fixedValue 288.15;
  p fixedValue 101325;
  composition volumeFraction
  {
    CH4 0.25;
    O2 0.15664556962025;
    N2 0.59335443037975;
    normalize true;
  }
}
patch d60_jet_06
{
  kind inlet;
  type fixedVelocityInlet;
  enabled true;
  allowEmpty true;
  priority 40;
  selector
  {
    source physicalBoundary;
    side south;
    markers (-1);
    region cylinderRing;
    axis x;
    center (0 0);
    radiusRange (0.00299952 0.00349992);
    axialCoordinate x;
    axialRange (-1e-10 1e-10);
  }
  targetMarker -1;
  writePressureGhost false;
  U expression (" 48.8+(-13609.1127098)*(r-(0.00299952))" " 0" " 0");
  T fixedValue 288.15;
  p fixedValue 101325;
  composition volumeFraction
  {
    CH4 0.25;
    O2 0.15664556962025;
    N2 0.59335443037975;
    normalize true;
  }
}
patch d60_jet_07
{
  kind inlet;
  type fixedVelocityInlet;
  enabled true;
  allowEmpty true;
  priority 40;
  selector
  {
    source physicalBoundary;
    side south;
    markers (-1);
    region cylinderRing;
    axis x;
    center (0 0);
    radiusRange (0.00349992 0.0036);
    axialCoordinate x;
    axialRange (-1e-10 1e-10);
  }
  targetMarker -1;
  writePressureGhost false;
  U expression (" 41.99+(-419564.348521)*(r-(0.00349992))" " 0" " 0");
  T fixedValue 288.15;
  p fixedValue 101325;
  composition volumeFraction
  {
    CH4 0.25;
    O2 0.15664556962025;
    N2 0.59335443037975;
    normalize true;
  }
}
patch d60_pilot_08
{
  kind inlet;
  type fixedVelocityInlet;
  enabled true;
  allowEmpty true;
  priority 30;
  selector
  {
    source physicalBoundary;
    side south;
    markers (-1);
    region cylinderRing;
    axis x;
    center (0 0);
    radiusRange (0.0036 0.0039996);
    axialCoordinate x;
    axialRange (-1e-10 1e-10);
  }
  targetMarker -1;
  writePressureGhost false;
  U expression (" 0+(8633.63363363)*(r-(0.0036))" " 0" " 0");
  T fixedValue 1880;
  p fixedValue 101325;
  composition massFraction
  {
    CO 0.00407;
    CO2 0.1098;
    H 2.48e-05;
    H2 0.000129;
    H2O 0.0942;
    N2 0.7342;
    NO 4.8e-06;
    O2 0.054;
    OH 0.0028;
    normalize true;
  }
}
patch d60_pilot_09
{
  kind inlet;
  type fixedVelocityInlet;
  enabled true;
  allowEmpty true;
  priority 30;
  selector
  {
    source physicalBoundary;
    side south;
    markers (-1);
    region cylinderRing;
    axis x;
    center (0 0);
    radiusRange (0.0039996 0.0045);
    axialCoordinate x;
    axialRange (-1e-10 1e-10);
  }
  targetMarker -1;
  writePressureGhost false;
  U expression (" 3.45+(16007.1942446)*(r-(0.0039996))" " 0" " 0");
  T fixedValue 1880;
  p fixedValue 101325;
  composition massFraction
  {
    CO 0.00407;
    CO2 0.1098;
    H 2.48e-05;
    H2 0.000129;
    H2O 0.0942;
    N2 0.7342;
    NO 4.8e-06;
    O2 0.054;
    OH 0.0028;
    normalize true;
  }
}
patch d60_pilot_10
{
  kind inlet;
  type fixedVelocityInlet;
  enabled true;
  allowEmpty true;
  priority 30;
  selector
  {
    source physicalBoundary;
    side south;
    markers (-1);
    region cylinderRing;
    axis x;
    center (0 0);
    radiusRange (0.0045 0.00499968);
    axialCoordinate x;
    axialRange (-1e-10 1e-10);
  }
  targetMarker -1;
  writePressureGhost false;
  U expression (" 11.46+(7444.76464938)*(r-(0.0045))" " 0" " 0");
  T fixedValue 1880;
  p fixedValue 101325;
  composition massFraction
  {
    CO 0.00407;
    CO2 0.1098;
    H 2.48e-05;
    H2 0.000129;
    H2O 0.0942;
    N2 0.7342;
    NO 4.8e-06;
    O2 0.054;
    OH 0.0028;
    normalize true;
  }
}
patch d60_pilot_11
{
  kind inlet;
  type fixedVelocityInlet;
  enabled true;
  allowEmpty true;
  priority 30;
  selector
  {
    source physicalBoundary;
    side south;
    markers (-1);
    region cylinderRing;
    axis x;
    center (0 0);
    radiusRange (0.00499968 0.00549936);
    axialCoordinate x;
    axialRange (-1e-10 1e-10);
  }
  targetMarker -1;
  writePressureGhost false;
  U expression (" 15.18+(540.345821326)*(r-(0.00499968))" " 0" " 0");
  T fixedValue 1880;
  p fixedValue 101325;
  composition massFraction
  {
    CO 0.00407;
    CO2 0.1098;
    H 2.48e-05;
    H2 0.000129;
    H2O 0.0942;
    N2 0.7342;
    NO 4.8e-06;
    O2 0.054;
    OH 0.0028;
    normalize true;
  }
}
patch d60_pilot_12
{
  kind inlet;
  type fixedVelocityInlet;
  enabled true;
  allowEmpty true;
  priority 30;
  selector
  {
    source physicalBoundary;
    side south;
    markers (-1);
    region cylinderRing;
    axis x;
    center (0 0);
    radiusRange (0.00549936 0.00599976);
    axialCoordinate x;
    axialRange (-1e-10 1e-10);
  }
  targetMarker -1;
  writePressureGhost false;
  U expression (" 15.45+(-599.520383693)*(r-(0.00549936))" " 0" " 0");
  T fixedValue 1880;
  p fixedValue 101325;
  composition massFraction
  {
    CO 0.00407;
    CO2 0.1098;
    H 2.48e-05;
    H2 0.000129;
    H2O 0.0942;
    N2 0.7342;
    NO 4.8e-06;
    O2 0.054;
    OH 0.0028;
    normalize true;
  }
}
patch d60_pilot_13
{
  kind inlet;
  type fixedVelocityInlet;
  enabled true;
  allowEmpty true;
  priority 30;
  selector
  {
    source physicalBoundary;
    side south;
    markers (-1);
    region cylinderRing;
    axis x;
    center (0 0);
    radiusRange (0.00599976 0.00649944);
    axialCoordinate x;
    axialRange (-1e-10 1e-10);
  }
  targetMarker -1;
  writePressureGhost false;
  U expression (" 15.15+(1641.05027217)*(r-(0.00599976))" " 0" " 0");
  T fixedValue 1880;
  p fixedValue 101325;
  composition massFraction
  {
    CO 0.00407;
    CO2 0.1098;
    H 2.48e-05;
    H2 0.000129;
    H2O 0.0942;
    N2 0.7342;
    NO 4.8e-06;
    O2 0.054;
    OH 0.0028;
    normalize true;
  }
}
patch d60_pilot_14
{
  kind inlet;
  type fixedVelocityInlet;
  enabled true;
  allowEmpty true;
  priority 30;
  selector
  {
    source physicalBoundary;
    side south;
    markers (-1);
    region cylinderRing;
    axis x;
    center (0 0);
    radiusRange (0.00649944 0.00699984);
    axialCoordinate x;
    axialRange (-1e-10 1e-10);
  }
  targetMarker -1;
  writePressureGhost false;
  U expression (" 15.97+(-819.34452438)*(r-(0.00649944))" " 0" " 0");
  T fixedValue 1880;
  p fixedValue 101325;
  composition massFraction
  {
    CO 0.00407;
    CO2 0.1098;
    H 2.48e-05;
    H2 0.000129;
    H2O 0.0942;
    N2 0.7342;
    NO 4.8e-06;
    O2 0.054;
    OH 0.0028;
    normalize true;
  }
}
patch d60_pilot_15
{
  kind inlet;
  type fixedVelocityInlet;
  enabled true;
  allowEmpty true;
  priority 30;
  selector
  {
    source physicalBoundary;
    side south;
    markers (-1);
    region cylinderRing;
    axis x;
    center (0 0);
    radiusRange (0.00699984 0.00749952);
    axialCoordinate x;
    axialRange (-1e-10 1e-10);
  }
  targetMarker -1;
  writePressureGhost false;
  U expression (" 15.56+(-280.179314761)*(r-(0.00699984))" " 0" " 0");
  T fixedValue 1880;
  p fixedValue 101325;
  composition massFraction
  {
    CO 0.00407;
    CO2 0.1098;
    H 2.48e-05;
    H2 0.000129;
    H2O 0.0942;
    N2 0.7342;
    NO 4.8e-06;
    O2 0.054;
    OH 0.0028;
    normalize true;
  }
}
patch d60_pilot_16
{
  kind inlet;
  type fixedVelocityInlet;
  enabled true;
  allowEmpty true;
  priority 30;
  selector
  {
    source physicalBoundary;
    side south;
    markers (-1);
    region cylinderRing;
    axis x;
    center (0 0);
    radiusRange (0.00749952 0.00799992);
    axialCoordinate x;
    axialRange (-1e-10 1e-10);
  }
  targetMarker -1;
  writePressureGhost false;
  U expression (" 15.42+(-759.392486011)*(r-(0.00749952))" " 0" " 0");
  T fixedValue 1880;
  p fixedValue 101325;
  composition massFraction
  {
    CO 0.00407;
    CO2 0.1098;
    H 2.48e-05;
    H2 0.000129;
    H2O 0.0942;
    N2 0.7342;
    NO 4.8e-06;
    O2 0.054;
    OH 0.0028;
    normalize true;
  }
}
patch d60_pilot_17
{
  kind inlet;
  type fixedVelocityInlet;
  enabled true;
  allowEmpty true;
  priority 30;
  selector
  {
    source physicalBoundary;
    side south;
    markers (-1);
    region cylinderRing;
    axis x;
    center (0 0);
    radiusRange (0.00799992 0.0084996);
    axialCoordinate x;
    axialRange (-1e-10 1e-10);
  }
  targetMarker -1;
  writePressureGhost false;
  U expression (" 15.04+(-1581.01184758)*(r-(0.00799992))" " 0" " 0");
  T fixedValue 1880;
  p fixedValue 101325;
  composition massFraction
  {
    CO 0.00407;
    CO2 0.1098;
    H 2.48e-05;
    H2 0.000129;
    H2O 0.0942;
    N2 0.7342;
    NO 4.8e-06;
    O2 0.054;
    OH 0.0028;
    normalize true;
  }
}
patch d60_pilot_18
{
  kind inlet;
  type fixedVelocityInlet;
  enabled true;
  allowEmpty true;
  priority 30;
  selector
  {
    source physicalBoundary;
    side south;
    markers (-1);
    region cylinderRing;
    axis x;
    center (0 0);
    radiusRange (0.0084996 0.008856);
    axialCoordinate x;
    axialRange (-1e-10 1e-10);
  }
  targetMarker -1;
  writePressureGhost false;
  U expression (" 14.25+(-9231.20089787)*(r-(0.0084996))" " 0" " 0");
  T fixedValue 1880;
  p fixedValue 101325;
  composition massFraction
  {
    CO 0.00407;
    CO2 0.1098;
    H 2.48e-05;
    H2 0.000129;
    H2O 0.0942;
    N2 0.7342;
    NO 4.8e-06;
    O2 0.054;
    OH 0.0028;
    normalize true;
  }
}
patch d60_pilot_19
{
  kind inlet;
  type fixedVelocityInlet;
  enabled true;
  allowEmpty true;
  priority 30;
  selector
  {
    source physicalBoundary;
    side south;
    markers (-1);
    region cylinderRing;
    axis x;
    center (0 0);
    radiusRange (0.008856 0.008928);
    axialCoordinate x;
    axialRange (-1e-10 1e-10);
  }
  targetMarker -1;
  writePressureGhost false;
  U expression (" 10.96+(-152222.222222)*(r-(0.008856))" " 0" " 0");
  T fixedValue 1880;
  p fixedValue 101325;
  composition massFraction
  {
    CO 0.00407;
    CO2 0.1098;
    H 2.48e-05;
    H2 0.000129;
    H2O 0.0942;
    N2 0.7342;
    NO 4.8e-06;
    O2 0.054;
    OH 0.0028;
    normalize true;
  }
}
patch d60_pilot_20
{
  kind inlet;
  type fixedVelocityInlet;
  enabled true;
  allowEmpty true;
  priority 30;
  selector
  {
    source physicalBoundary;
    side south;
    markers (-1);
    region cylinderRing;
    axis x;
    center (0 0);
    radiusRange (0.008928 0.0091);
    axialCoordinate x;
    axialRange (-1e-10 1e-10);
  }
  targetMarker -1;
  writePressureGhost false;
  U expression (" 0+(1819.1995522)*(r-(0.008928))" " 0" " 0");
  T fixedValue 1880;
  p fixedValue 101325;
  composition massFraction
  {
    CO 0.00407;
    CO2 0.1098;
    H 2.48e-05;
    H2 0.000129;
    H2O 0.0942;
    N2 0.7342;
    NO 4.8e-06;
    O2 0.054;
    OH 0.0028;
    normalize true;
  }
}
patch d60_coflow_21
{
  kind inlet;
  type fixedVelocityInlet;
  enabled true;
  allowEmpty true;
  priority 20;
  selector
  {
    source physicalBoundary;
    side south;
    markers (-1);
    region cylinderRing;
    axis x;
    center (0 0);
    radiusRange (0.0091 0.00949968);
    axialCoordinate x;
    axialRange (-1e-10 1e-10);
  }
  targetMarker -1;
  writePressureGhost false;
  U expression (" 0.312902322978+(1819.1995522)*(r-(0.0091))" " 0" " 0");
  T fixedValue 288.15;
  p fixedValue 101325;
  composition volumeFraction
  {
    O2 0.20886075949367;
    N2 0.79113924050633;
    normalize true;
  }
}
patch d60_coflow_22
{
  kind inlet;
  type fixedVelocityInlet;
  enabled true;
  allowEmpty true;
  priority 20;
  selector
  {
    source physicalBoundary;
    side south;
    markers (-1);
    region cylinderRing;
    axis x;
    center (0 0);
    radiusRange (0.00949968 0.00999936);
    axialCoordinate x;
    axialRange (-1e-10 1e-10);
  }
  targetMarker -1;
  writePressureGhost false;
  U expression (" 1.04+(-60.0384245917)*(r-(0.00949968))" " 0" " 0");
  T fixedValue 288.15;
  p fixedValue 101325;
  composition volumeFraction
  {
    O2 0.20886075949367;
    N2 0.79113924050633;
    normalize true;
  }
}
patch d60_coflow_23
{
  kind inlet;
  type fixedVelocityInlet;
  enabled true;
  allowEmpty true;
  priority 20;
  selector
  {
    source physicalBoundary;
    side south;
    markers (-1);
    region cylinderRing;
    axis x;
    center (0 0);
    radiusRange (0.00999936 0.01049976);
    axialCoordinate x;
    axialRange (-1e-10 1e-10);
  }
  targetMarker -1;
  writePressureGhost false;
  U expression (" 1.01+(119.904076739)*(r-(0.00999936))" " 0" " 0");
  T fixedValue 288.15;
  p fixedValue 101325;
  composition volumeFraction
  {
    O2 0.20886075949367;
    N2 0.79113924050633;
    normalize true;
  }
}
patch d60_coflow_24
{
  kind inlet;
  type fixedVelocityInlet;
  enabled true;
  allowEmpty true;
  priority 20;
  selector
  {
    source physicalBoundary;
    side south;
    markers (-1);
    region cylinderRing;
    axis x;
    center (0 0);
    radiusRange (0.01049976 0.01514952);
    axialCoordinate x;
    axialRange (-1e-10 1e-10);
  }
  targetMarker -1;
  writePressureGhost false;
  U expression (" 1.07+(-10.7532431781)*(r-(0.01049976))" " 0" " 0");
  T fixedValue 288.15;
  p fixedValue 101325;
  composition volumeFraction
  {
    O2 0.20886075949367;
    N2 0.79113924050633;
    normalize true;
  }
}
patch d60_coflow_25
{
  kind inlet;
  type fixedVelocityInlet;
  enabled true;
  allowEmpty true;
  priority 20;
  selector
  {
    source physicalBoundary;
    side south;
    markers (-1);
    region cylinderRing;
    axis x;
    center (0 0);
    radiusRange (0.01514952 1e+20);
    axialCoordinate x;
    axialRange (-1e-10 1e-10);
  }
  targetMarker -1;
  writePressureGhost false;
  U expression (" 1.02" " 0" " 0");
  T fixedValue 288.15;
  p fixedValue 101325;
  composition volumeFraction
  {
    O2 0.20886075949367;
    N2 0.79113924050633;
    normalize true;
  }
}
patch d60_exit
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
  T fixedValue 288.15;
  relaxationSigma 0.28;
  characteristicLength 0.005266;
  pressureRampSteps 0;
}
patch d60_side_slip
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
    bounds (-1e20 0.50400000810623169 -1e20 1e20 -1e20 1e20);
  }
  targetMarker -3;
}
patch d60_side_pressure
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
    bounds (0.50400000810623169 1e20 -1e20 1e20 -1e20 1e20);
  }
  targetMarker -6;
}
