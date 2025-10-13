within TRANSFORM.Fluid.ClosureRelations.Geometry.Models;
package DistributedVolume_1D_ver1
  " sin(theta) 제거 / [ 변경사항 ] 검색해볼 것. "

  extends Icons.VariantsPackage;
  model GenericPipe
    constant Integer figure=1 "Index for Icon figure" annotation (choices(
        choice=1 "Pipe",
        choice=2 "Annulus",
        choice=3 "Duct"));
    parameter Integer nV(min=1) = 1 "Number of volume nodes";
    parameter Integer nSurfaces=1 "Number of transfer (heat/mass) surfaces";
    input SI.Length dimensions[nV]=4*crossAreas ./ perimeters
      "Characteristic dimension (e.g., hydraulic diameter)"
      annotation (Dialog(group="Inputs"));
    input SI.Area crossAreas[nV]=pi*dimensions .* dimensions ./ 4
      "Cross sectional area of unit volumes"
      annotation (Dialog(group="Inputs"));
    input SI.Length perimeters[nV]=4*crossAreas ./ dimensions
      "Wetted perimeter of unit volumes"
      annotation (Dialog(group="Inputs"));
    input SI.Length dlengths[nV]=ones(nV) "Unit cell length"
      annotation (Dialog(group="Inputs"));
    input SI.Height[nV] roughnesses=fill(2.5e-5, nV)
      "Average heights of surface asperities"
      annotation (Dialog(group="Inputs"));
    input SI.Area surfaceAreas[nV,nSurfaces]={{if j == 1 then perimeters[i]*dlengths[i] else 0 for j in 1:nSurfaces} for i in 1:nV}
      "Discretized area per transfer surface"
      annotation (Dialog(group="Inputs"));
    // Elevation
    // input SI.Angle[nV] angles(each min=-Modelica.Constants.pi/2-0.01,each max=Modelica.Constants.pi/2+0.01)=fill(0,nV) "Vertical angle from the horizontal (-pi/2 <= x <= pi/2)"
    // input SI.Length[nV] dheights=dlengths.*sin(angles)  "Height(port_b) - Height(port_a)" " 변경사항 "
    input SI.Length[nV] dheights=dlengths  "Height(port_b) - Height(port_a)"
      annotation (Dialog(group="Inputs Elevation"));
    input SI.Length height_a=0
      "Elevation at port_a: Reference value only. No impact on calculations."
      annotation (Dialog(group="Inputs Elevation"));
    output SI.Length height_b=height_a + sum(dheights)
      "Elevation at port_b: Reference value only. No impact on calculations."
      annotation (Dialog(group="Inputs Elevation", enable=false));
    SI.Volume Vs[nV]=crossAreas .* dlengths "Unit volumes";
    SI.Volume V_total=sum(Vs) "Total volume of component";
    SI.Area surfaceAreas_nVtotal[nV]={sum(surfaceAreas[1, :]) for i in 1:nV}
      "Total surface area for each volume node";
    SI.Area surfaceArea_total=sum(surfaceAreas_nVtotal) "Total surface area";
    Real dxs[nV]=dlengths/sum(dlengths) "Fractional lengths";
  equation
    for i in 1:nV loop
      assert(dimensions[i] > 0, "Characteristic dimension must be > 0");
      assert(dlengths[i] >= abs(dheights[i]), "Geometry dlengths must be greater or equal to abs(dheights)");
    end for;
      annotation (Dialog(group="Inputs Elevation"),
                Icon(coordinateSystem(preserveAspectRatio=false), graphics={
            Bitmap(extent={{-100,-100},{100,100}}, fileName="modelica://TRANSFORM/Resources/Images/Icons/Geometry_genericVolume.jpg")}),
        Diagram(coordinateSystem(preserveAspectRatio=false)));
  end GenericPipe;

  model GenericAnnulus
    import Modelica.Constants.pi;
    input SI.Length rs_inner[nV] = zeros(nV) "Inner radius"
      annotation (Dialog(group="Inputs"));
    input SI.Length rs_outer[nV] = ones(nV) "Outer radius"
      annotation (Dialog(group="Inputs"));
    extends
      TRANSFORM.Fluid.ClosureRelations.Geometry.Models.DistributedVolume_1D_ver1.GenericPipe(
      final figure=2,
      final dimensions=4*crossAreas ./ perimeters,
      final crossAreas=pi*(rs_outer .^ 2 - rs_inner .^ 2),
      final perimeters=2*pi*(rs_outer + rs_inner),
      surfaceAreas={{if j == 1 then 2*pi*rs_inner[i]*dlengths[i] + 2*pi*
          rs_outer[i]*dlengths[i] else 0 for j in 1:nSurfaces} for i in 1:nV});
    annotation (Documentation(info="A general annulus model that allows segment-wise variation of inner and outer radii."),
                Icon(coordinateSystem(preserveAspectRatio=false)), Diagram(
          coordinateSystem(preserveAspectRatio=false)));
  end GenericAnnulus;

  model GenericDuct
    import Modelica.Constants.pi;
    input SI.Length widths_inner[nV] = zeros(nV) "Inner duct width"
      annotation (Dialog(group="Inputs"));
    input SI.Length heights_inner[nV] = zeros(nV) "Inner duct height"
      annotation (Dialog(group="Inputs"));
    input SI.Length widths_outer[nV] = ones(nV) "Outer duct width"
      annotation (Dialog(group="Inputs"));
    input SI.Length heights_outer[nV] = ones(nV) "Outer duct height"
      annotation (Dialog(group="Inputs"));
    extends
      TRANSFORM.Fluid.ClosureRelations.Geometry.Models.DistributedVolume_1D_ver1.GenericPipe(
      final figure=3,
      final dimensions=4*crossAreas ./ perimeters,
      final crossAreas=widths_outer .* heights_outer - widths_inner .*
          heights_inner,
      final perimeters=2*widths_outer + 2*heights_outer + 2*widths_inner + 2*
          heights_inner,
      surfaceAreas={{if j == 1 then 2*widths_inner[i]*dlengths[i] + 2*
          heights_inner[i]*dlengths[i] + 2*widths_outer[i]*dlengths[i] + 2*
          heights_outer[i]*dlengths[i] else 0 for j in 1:nSurfaces} for i in 1:
          nV});
    annotation (Icon(coordinateSystem(preserveAspectRatio=false)), Diagram(
          coordinateSystem(preserveAspectRatio=false)));
  end GenericDuct;

  model StraightPipe
    input SI.Length dimension = 4*crossArea/perimeter "Characteristic dimension (e.g., hydraulic diameter)"
     annotation (Dialog(group="Inputs"));
    input SI.Area crossArea = pi*dimension*dimension/4 "Cross-sectional flow areas"
     annotation (Dialog(group="Inputs"));
    input SI.Length perimeter=4*crossArea/dimension "Wetted perimeters"
     annotation (Dialog(group="Inputs"));
    input SI.Length length = 1.0 "Pipe length"
      annotation (Dialog(group="Inputs"));
    input SI.Height roughness = 2.5e-5 "Average heights of surface asperities"
      annotation (Dialog(group="Inputs"));
    input SI.Area surfaceArea[nSurfaces] = {if i == 1 then perimeter*length else 0 for i in 1:nSurfaces} "Area per transfer surface"
     annotation (Dialog(group="Inputs"));
    // Static head
    // input SI.Angle angle=0.0 "Vertical angle from the horizontal (-pi/2 < x <= pi/2)"
    // input SI.Length dheight= length*sin(angle)      "Height(port_b) - Height(port_a) distributed by flow segment"      annotation (Dialog(group="Inputs Elevation"));
    input SI.Length dheight= length      "Height(port_b) - Height(port_a) distributed by flow segment 변경사항 "         annotation (Dialog(group="Inputs Elevation"));
    extends
      TRANSFORM.Fluid.ClosureRelations.Geometry.Models.DistributedVolume_1D_ver1.GenericPipe(
      final figure=1,
      final dimensions=fill(4*crossArea/perimeter, nV),
      final crossAreas=fill(crossArea, nV),
      final perimeters=fill(perimeter, nV),
      final dlengths=fill(length/nV, nV),
      final roughnesses=fill(roughness, nV),
      final surfaceAreas=transpose({fill(surfaceArea[i]/nV, nV) for i in 1:
          nSurfaces}),
      final dheights=fill(dheight/nV, nV));
      //final angles=fill(angle, nV),
      annotation (Dialog(group="Inputs Elevation"),
                Icon(coordinateSystem(preserveAspectRatio=false)), Diagram(
          coordinateSystem(preserveAspectRatio=false)));
  end StraightPipe;

  model StraightAnnulus
    import Modelica.Constants.pi;
    input SI.Length r_inner = 0 "Inner radius"
      annotation (Dialog(group="Inputs"));
    input SI.Length r_outer = 1.0 "Outer radius"
      annotation (Dialog(group="Inputs"));
    input SI.Length length = 1.0 "Pipe length"
      annotation (Dialog(group="Inputs"));
    input SI.Height roughness = 2.5e-5 "Average heights of surface asperities"
      annotation (Dialog(group="Inputs"));
    input SI.Area surfaceArea[nSurfaces] = {if i == 1 then 2*pi*r_inner*length + 2*pi*r_outer*length else 0 for i in 1:nSurfaces} "Area per transfer surface"
     annotation (Dialog(group="Inputs"));
    // Static head
    input SI.Angle angle=0.0 "Vertical angle from the horizontal  (-pi/2 < x <= pi/2)"
      annotation (Dialog(group="Inputs Elevation"));
    input SI.Length dheight= length*sin(angle)
      "Height(port_b) - Height(port_a) distributed by flow segment"
      annotation (Dialog(group="Inputs Elevation"));
    extends
      TRANSFORM.Fluid.ClosureRelations.Geometry.Models.DistributedVolume_1D_ver1.GenericPipe(
      final figure=2,
      final dimensions=4*crossAreas ./ perimeters,
      final crossAreas=fill(pi*(r_outer^2 - r_inner^2), nV),
      final perimeters=fill(2*pi*(r_outer + r_inner), nV),
      final dlengths=fill(length/nV, nV),
      final roughnesses=fill(roughness, nV),
      final surfaceAreas=transpose({fill(surfaceArea[i]/nV, nV) for i in 1:
          nSurfaces}),
      final angles=fill(angle, nV),
      final dheights=fill(dheight/nV, nV));
    annotation (Documentation(info="A specialized annulus model for uniform radii and length, automatically divided into equal segments."),
          Icon(coordinateSystem(preserveAspectRatio=false)), Diagram(
          coordinateSystem(preserveAspectRatio=false)));
  end StraightAnnulus;

  model StraightDuct
    import Modelica.Constants.pi;
    input SI.Length width_inner = 0 "Inner duct width"
      annotation (Dialog(group="Inputs"));
    input SI.Length height_inner = 0 "Inner duct height"
      annotation (Dialog(group="Inputs"));
    input SI.Length width_outer = 1.0 "Outer duct width"
      annotation (Dialog(group="Inputs"));
    input SI.Length height_outer = 1.0 "Outer duct height"
      annotation (Dialog(group="Inputs"));
    input SI.Length length = 1.0 "Duct length"
      annotation (Dialog(group="Inputs"));
    input SI.Height roughness = 2.5e-5 "Average heights of surface asperities"
      annotation (Dialog(group="Inputs"));
    // Surface Area
    input SI.Area surfaceArea[nSurfaces] = {if i == 1 then 2*width_inner*length + 2*height_inner*length + 2*width_outer*length + 2*height_outer*length else 0 for i in 1:nSurfaces} "Area per transfer surface"
     annotation (Dialog(group="Inputs"));
    // Static head
    input SI.Angle angle=0.0 "Vertical angle from the horizontal  (-pi/2 < x <= pi/2)"
      annotation (Dialog(group="Inputs Elevation"));
    input SI.Length dheight= length*sin(angle)
      "Height(port_b) - Height(port_a) distributed by flow segment"
      annotation (Dialog(group="Inputs Elevation"));
    extends
      TRANSFORM.Fluid.ClosureRelations.Geometry.Models.DistributedVolume_1D_ver1.GenericPipe(
      final figure=3,
      final dimensions=4*crossAreas ./ perimeters,
      final crossAreas=fill(width_outer*height_outer - width_inner*height_inner,
          nV),
      final perimeters=fill(2*width_outer + 2*height_outer + 2*width_inner + 2*
          height_inner, nV),
      final dlengths=fill(length/nV, nV),
      final roughnesses=fill(roughness, nV),
      final surfaceAreas=transpose({fill(surfaceArea[i]/nV, nV) for i in 1:
          nSurfaces}),
      final angles=fill(angle, nV),
      final dheights=fill(dheight/nV, nV));
    annotation (Icon(coordinateSystem(preserveAspectRatio=false)), Diagram(
          coordinateSystem(preserveAspectRatio=false)));
  end StraightDuct;

  model ShellSide_STHX
    "Shell and Tube HX | Shell Side (use straight geometry for tube side): Shell side of a heat exchanger with correction for unequal overall tube and shell lengths"
    parameter Real nTubes(min=0)=1 "Number of parallel tubes";
    input SI.Length length_shell = 1.0 "Overall shell side length"
      annotation (Dialog(group="Inputs"));
    input SI.Diameter D_o_shell=4*crossAreaEmpty_shell/perimeterEmpty_shell "Outer diameter of shell"
      annotation (Dialog(group="Inputs"));
    input SI.Diameter D_i_shell=0  "Inner diameter of shell"
      annotation (Dialog(group="Inputs"));
    input SI.Area crossAreaEmpty_shell = 0.25*pi*(D_o_shell^2-D_i_shell^2) "Cross-sectional area of an empty shell (i.e., no tubes)"
      annotation (Dialog(group="Inputs"));
    input SI.Length perimeterEmpty_shell = pi*(D_o_shell+D_i_shell) "Wetted perimeter of an empty shell (i.e., no tubes)"
      annotation (Dialog(group="Inputs"));
    input SI.Area surfaceArea_shell = pi*D_o_tube*length_tube*nTubes "Heat Transfer surface area"
      annotation (Dialog(group="Inputs"));
    extends StraightPipe(
        final length = length_shell,
        final dimension = 4*crossAreaEmpty_shell/perimeterEmpty_shell,
        final crossArea = crossArea_shell,
        final perimeter = perimeter_shell,
        final surfaceArea = {if i == 1 then surfaceArea_shell + 0 else 0 for i in 1:nSurfaces});
    input SI.Length length_tube "Overall tube side length"
      annotation (Dialog(group="Inputs: Tube"));
    input SI.Length D_o_tube   "Outer diameter of tubes"
      annotation (Dialog(group="Inputs: Tube"));
    Units.NonDim lengthRatio = length_tube/length_shell "Ratio of tube length to shell length";
    SI.Area crossAreaWithLratio_tube = 0.25*pi*D_o_tube*D_o_tube*nTubes*lengthRatio "Estimate of cross sectional area of tubes (exact if tubes are circular) with an unequal shell-tube length factor correction";
    SI.Length perimeterWithLratio_tube = pi*D_o_tube*nTubes*lengthRatio "Wetted perimeter of tubes in shell with an unequal shell-tube length factor correction";
    SI.Area crossArea_shell = crossAreaEmpty_shell-crossAreaWithLratio_tube "Cross-sectional flow area of shell";
    SI.Length perimeter_shell = perimeterEmpty_shell + perimeterWithLratio_tube "Wetted perimeter of shell";
  equation
    assert(crossArea_shell > 0, "Cross flow area of tubes is greater than the area of the empty shell");
    annotation (defaultComponentName="geometry",
      Icon(coordinateSystem(preserveAspectRatio=false)), Diagram(
          coordinateSystem(preserveAspectRatio=false)));
  end ShellSide_STHX;

  model StandardPipe "StandardPipe | Uses NPS Schedules"
    replaceable model NPS =
        TRANSFORM.Fluid.ClosureRelations.Geometry.NPS.NPS_6
    constrainedby
      TRANSFORM.Fluid.ClosureRelations.Geometry.NPS.PartialNPSrecord                 annotation(Dialog(group="Geometry"),choicesAllMatching=true);
    NPS nps;

    input SI.Length length = 1.0 "Pipe length"
      annotation (Dialog(group="Inputs"));
    input SI.Height roughness = 2.5e-5 "Average heights of surface asperities"
      annotation (Dialog(group="Inputs"));
    input SI.Area surfaceArea[nSurfaces] = {if i == 1 then nps.perimeter*length else 0 for i in 1:nSurfaces} "Area per transfer surface"
     annotation (Dialog(group="Inputs"));
    // Static head
    input SI.Angle angle=0.0 "Vertical angle from the horizontal (-pi/2 < x <= pi/2)"
      annotation (Dialog(group="Inputs Elevation"));
    input SI.Length dheight= length*sin(angle)
      "Height(port_b) - Height(port_a) distributed by flow segment"
      annotation (Dialog(group="Inputs Elevation"));
    extends
      TRANSFORM.Fluid.ClosureRelations.Geometry.Models.DistributedVolume_1D_ver1.GenericPipe(
      final figure=1,
      final dimensions=fill(nps.dimension, nV),
      final crossAreas=fill(nps.crossArea, nV),
      final perimeters=fill(nps.perimeter, nV),
      final dlengths=fill(length/nV, nV),
      final roughnesses=fill(roughness, nV),
      final surfaceAreas=transpose({fill(surfaceArea[i]/nV, nV) for i in 1:
          nSurfaces}),
      final angles=fill(angle, nV),
      final dheights=fill(dheight/nV, nV));

    extends Icons.UnderConstruction;
    annotation (Icon(coordinateSystem(preserveAspectRatio=false)), Diagram(
          coordinateSystem(preserveAspectRatio=false)));
  end StandardPipe;

  package HeatExchanger
    extends TRANSFORM.Icons.VariantsPackage;
    model GenericHX
      import TRANSFORM.Math.fillArray_1D;
      parameter Integer nV(min=1) = 1 "Number of volume nodes";
      parameter Integer nSurfaces_shell=1 "Number of transfer (heat/mass) surfaces"
      annotation (Dialog(tab="Shell Side"));
      input SI.Length dimensions_shell[nV]= 4*crossAreas_shell ./ perimeters_shell
        "Characteristic dimension (e.g., hydraulic diameter)"
        annotation (Dialog(tab="Shell Side",group="Inputs"));
      input SI.Area crossAreas_shell[nV]=0.25*pi*dimensions_shell .* dimensions_shell
        "Cross sectional area of unit volumes"
        annotation (Dialog(tab="Shell Side",group="Inputs"));
      input SI.Length perimeters_shell[nV]=4*crossAreas_shell ./ dimensions_shell
        "Wetted perimeter of unit volumes"
        annotation (Dialog(tab="Shell Side",group="Inputs"));
      input SI.Length dlengths_shell[nV]=ones(nV) "Unit cell length"
        annotation (Dialog(tab="Shell Side",group="Inputs"));
      input SI.Height[nV] roughnesses_shell=fill(2.5e-5, nV)
        "Average heights of surface asperities"
        annotation (Dialog(tab="Shell Side",group="Inputs"));
      input SI.Area surfaceAreas_shell[nV,nSurfaces_shell]={{if j == 1 then pi*dimensions_tube_outer[i]*dlengths_tube[i]*nTubes else 0 for j in 1:nSurfaces_shell} for i in 1:nV}
        "Discretized area per transfer surface"
        annotation (Dialog(tab="Shell Side",group="Inputs"));
      // Elevation
      input SI.Angle[nV] angles_shell=fill(0,nV) "Vertical angle from the horizontal  (-pi/2 < x <= pi/2)"
        annotation (Dialog(tab="Shell Side",group="Inputs Elevation"));
      input SI.Length[nV] dheights_shell=dlengths_shell.*sin(angles_shell)  "Height(port_b) - Height(port_a)"
        annotation (Dialog(tab="Shell Side",group="Inputs Elevation"));
      input SI.Length height_a_shell=0
        "Elevation at port_a: Reference value only. No impact on calculations."
        annotation (Dialog(tab="Shell Side",group="Inputs Elevation"));
      output SI.Length height_b_shell=height_a_shell + sum(dheights_shell)
        "Elevation at port_b: Reference value only. No impact on calculations."
        annotation (Dialog(tab="Shell Side",group="Inputs Elevation", enable=false));
      // Tube Side
      parameter Real nTubes=1 "# of tubes per heat exchanger" annotation (Dialog(tab="Tube Side"));
      parameter Integer nR(min=1) = 1 "Number of radial nodes in wall (r-direction)" annotation(Dialog(tab="Tube Side"));
      parameter Integer nSurfaces_tube=1 "Number of transfer (heat/mass) surfaces"
      annotation (Dialog(tab="Tube Side"));
      input SI.Length dimensions_tube[nV]= 4*crossAreas_tube ./ perimeters_tube
        "Characteristic dimension (e.g., hydraulic diameter)"
        annotation (Dialog(tab="Tube Side",group="Inputs"));
      input SI.Area crossAreas_tube[nV]=0.25*pi*dimensions_tube .* dimensions_tube
        "Cross sectional area of unit volumes"
        annotation (Dialog(tab="Tube Side",group="Inputs"));
      input SI.Length perimeters_tube[nV]=4*crossAreas_tube ./ dimensions_tube
        "Wetted perimeter of unit volumes"
        annotation (Dialog(tab="Tube Side",group="Inputs"));
      input SI.Length dlengths_tube[nV]=ones(nV) "Unit cell length"
        annotation (Dialog(tab="Tube Side",group="Inputs"));
      input SI.Height[nV] roughnesses_tube=fill(2.5e-5, nV)
        "Average heights of surface asperities"
        annotation (Dialog(tab="Tube Side",group="Inputs"));
      input SI.Area surfaceAreas_tube[nV,nSurfaces_tube]={{if j ==1 then perimeters_tube[i]* dlengths_tube[i] else 0 for j in 1:nSurfaces_tube} for i in 1:nV}
        "Discretized area per transfer surface"
        annotation (Dialog(tab="Tube Side",group="Inputs"));
      // Elevation
      input SI.Angle[nV] angles_tube=fill(0,nV) "Vertical angle from the horizontal  (-pi/2 < x <= pi/2)"
        annotation (Dialog(tab="Tube Side",group="Inputs Elevation"));
      input SI.Length[nV] dheights_tube=dlengths_tube.*sin(angles_tube)  "Height(port_b) - Height(port_a)"
        annotation (Dialog(tab="Tube Side",group="Inputs Elevation"));
      input SI.Length height_a_tube=0
        "Elevation at port_a: Reference value only. No impact on calculations."
        annotation (Dialog(tab="Tube Side",group="Inputs Elevation"));
      output SI.Length height_b_tube=height_a_tube + sum(dheights_tube)
        "Elevation at port_b: Reference value only. No impact on calculations."
        annotation (Dialog(tab="Tube Side",group="Inputs Elevation", enable=false));
      // Tube Wall
      input SI.Length ths_wall[nV]=fill(0.001, nV)
        "Tube wall thickness"
        annotation (Dialog(tab="Tube Side",group="Inputs: Tube Wall"));
      input SI.Length drs[nR,nV](min=0) = fillArray_1D(ths_wall/nR, nR) "Tube unit volume lengths of r-dimension"
        annotation (Dialog(tab="Tube Side", group="Inputs: Tube Wall"));
      SI.Length dimensions_tube_outer[nV] = {dimensions_tube[i] + 2*sum(drs[:,i]) for i in 1:nV} "Tube outer diameter";
      SI.Length D_o_tube = sum(dimensions_tube_outer)/nV "Tube outer average diameter";
    equation
      for i in 1:nV loop
        assert(dimensions_shell[i] > 0, "Characteristic dimension must be > 0");
        assert(dlengths_shell[i] >= abs(dheights_shell[i]), "Geometry dlengths_shell must be greater or equal to abs(dheights_shell)");
        assert(dimensions_shell[i] > 0, "Characteristic dimension must be > 0");
        assert(dlengths_shell[i] >= abs(dheights_shell[i]), "Geometry dlengths_shell must be greater or equal to abs(dheights_shell)");
        assert(dimensions_tube[i] > 0, "Characteristic dimension must be > 0");
        assert(dlengths_tube[i] >= abs(dheights_tube[i]), "Geometry dlengths_tube must be greater or equal to abs(dheights_tube)");
        assert(dimensions_tube[i] > 0, "Characteristic dimension must be > 0");
        assert(dlengths_tube[i] >= abs(dheights_tube[i]), "Geometry dlengths_tube must be greater or equal to abs(dheights_tube)");
      end for;
      annotation (Icon(coordinateSystem(preserveAspectRatio=false), graphics={
                                                                    Bitmap(extent={{
                  -100,-100},{100,100}}, fileName="modelica://TRANSFORM/Resources/Images/Icons/Geometry_genericVolume.jpg")}),
                                                                     Diagram(
            coordinateSystem(preserveAspectRatio=false)));
    end GenericHX;

    model StraightPipeHX
      extends GenericHX(
        final dimensions_shell=fill(dimension_shell, nV),
        final crossAreas_shell=fill(crossArea_shell, nV),
        final perimeters_shell=fill(perimeter_shell, nV),
        final dlengths_shell=fill(length_shell/nV, nV),
        final roughnesses_shell=fill(roughness_shell, nV),
        final angles_shell=fill(angle_shell,nV),
        final dheights_shell=fill(dheight_shell/nV, nV),
        final surfaceAreas_shell=transpose({fill(surfaceArea_shell[i]/nV, nV) for i in
                1:nSurfaces_shell}),
        final dimensions_tube=fill(dimension_tube, nV),
        final crossAreas_tube=fill(crossArea_tube, nV),
        final perimeters_tube=fill(perimeter_tube, nV),
        final dlengths_tube=fill(length_tube/nV, nV),
        final roughnesses_tube=fill(roughness_tube, nV),
        final angles_tube=fill(angle_tube,nV),
        final dheights_tube=fill(dheight_tube/nV, nV),
        final surfaceAreas_tube=transpose({fill(surfaceArea_tube[i]/nV, nV) for i in
                1:nSurfaces_tube}),
        final ths_wall = fill(th_wall,nV),
        drs=fill(th_wall/nR,nR,nV));
      // Shell Side
      input SI.Length dimension_shell=4*crossArea_shell/perimeter_shell
        "Characteristic dimension (e.g., hydraulic diameter)"
        annotation (Dialog(tab="Shell Side", group="Inputs"));
      input SI.Area crossArea_shell=0.25*pi*dimension_shell*dimension_shell
        "Cross-sectional flow areas"
        annotation (Dialog(tab="Shell Side", group="Inputs"));
      input SI.Length perimeter_shell=4*crossArea_shell/dimension_shell
        "Wetted perimeters"
        annotation (Dialog(tab="Shell Side", group="Inputs"));
      input SI.Length length_shell=1.0 "Pipe length"
        annotation (Dialog(tab="Shell Side", group="Inputs"));
      input SI.Height roughness_shell=2.5e-5
        "Average heights of surface asperities"
        annotation (Dialog(tab="Shell Side", group="Inputs"));
      input SI.Area surfaceArea_shell[nSurfaces_shell]={if i == 1 then pi*D_o_tube*length_tube*nTubes else 0 for i in 1:nSurfaces_shell} "Outer surface area"
        annotation (Dialog(tab="Shell Side", group="Inputs"));
      // Static head
      input SI.Angle angle_shell=0.0 "Vertical angle from the horizontal  (-pi/2 < x <= pi/2)"
        annotation (Dialog(tab="Shell Side", group="Inputs Elevation"));
      input SI.Length dheight_shell= length_shell*sin(angle_shell)
        "Height(port_b) - Height(port_a) distributed by flow segment"
        annotation (Dialog(tab="Shell Side", group="Inputs Elevation"));
      // Tube Side
      input SI.Length dimension_tube=4*crossArea_tube/perimeter_tube
        "Characteristic dimension (e.g., hydraulic diameter)"
        annotation (Dialog(tab="Tube Side", group="Inputs"));
      input SI.Area crossArea_tube=0.25*pi*dimension_tube*dimension_tube
        "Cross-sectional flow areas"
        annotation (Dialog(tab="Tube Side", group="Inputs"));
      input SI.Length perimeter_tube=4*crossArea_tube/dimension_tube
        "Wetted perimeters"
        annotation (Dialog(tab="Tube Side", group="Inputs"));
      input SI.Length length_tube=1.0 "Pipe length"
        annotation (Dialog(tab="Tube Side", group="Inputs"));
      input SI.Height roughness_tube=2.5e-5 "Average heights of surface asperities"
        annotation (Dialog(tab="Tube Side", group="Inputs"));
      input SI.Area surfaceArea_tube[nSurfaces_tube]={if i ==1 then perimeter_tube*length_tube else 0 for i in 1:nSurfaces_tube} "Inner surface area"
        annotation (Dialog(tab="Tube Side", group="Inputs"));
      // Static head
      input SI.Angle angle_tube=0.0 "Vertical angle from the horizontal  (-pi/2 < x <= pi/2)"
        annotation (Dialog(tab="Tube Side", group="Inputs Elevation"));
      input SI.Length dheight_tube= length_tube*sin(angle_tube)
        "Height(port_b) - Height(port_a) distributed by flow segment"
        annotation (Dialog(tab="Tube Side", group="Inputs Elevation"));
      input SI.Length th_wall=0.001 "Tube wall thickness"
        annotation (Dialog(tab="Tube Side",group="Inputs: Tube Wall"));
      SI.Length dimension_tube_outer = sum(dimensions_tube_outer)/nV "Tube outer diameter";
      annotation (Icon(coordinateSystem(preserveAspectRatio=false)), Diagram(
            coordinateSystem(preserveAspectRatio=false)));
    end StraightPipeHX;

    model ConcentricTubeHX
      input SI.Diameter D_o_shell=4*crossAreaEmpty_shell/perimeterEmpty_shell  "Outer diameter of shell"
        annotation(Dialog(tab="Shell Side",group="Inputs"));
      input SI.Area crossAreaEmpty_shell = 0.25*pi*D_o_shell^2 "Cross-sectional area of an empty shell (i.e., no tubes)"
        annotation(Dialog(tab="Shell Side",group="Inputs"));
      input SI.Length perimeterEmpty_shell = pi*D_o_shell "Wetted perimeter of an empty shell (i.e., no tubes)"
        annotation(Dialog(tab="Shell Side",group="Inputs"));
      extends StraightPipeHX(
      final nTubes=1,
      surfaceArea_tube={if i ==1 then perimeter_tube*length_tube else 0 for i in 1:nSurfaces_tube},
      surfaceArea_shell={if i == 1 then pi*D_o_tube*length_tube else 0 for i in 1:nSurfaces_shell},
      final dimension_shell = 4*crossAreaNew_shell/perimeterNew_shell,
      final crossArea_shell=crossAreaNew_shell,
      final perimeter_shell=perimeterNew_shell,
      final length_shell=length_tube);
      // Translate input parameters to best estimate of dimensions for closure models (i.e., flow and heat transfer models)
    protected
      SI.Area crossAreaNew_shell = crossAreaEmpty_shell-0.25*pi*D_o_tube^2 "Cross-sectional flow area of shell";
      SI.Length perimeterNew_shell = perimeterEmpty_shell + pi*D_o_tube "Wetted perimeter of shell";
    equation
      assert(crossAreaNew_shell > 0, "Cross flow area of tubes is greater than the area of the empty shell");
      annotation (Icon(coordinateSystem(preserveAspectRatio=false)), Diagram(
            coordinateSystem(preserveAspectRatio=false)));
    end ConcentricTubeHX;

    model ShellAndTubeHX
      input SI.Diameter D_i_shell=0  "Inner diameter of shell (if shell is an annulus)"
        annotation(Dialog(tab="Shell Side",group="Inputs"));
      input SI.Diameter D_o_shell=4*crossAreaEmpty_shell/perimeterEmpty_shell  "Outer diameter of shell"
        annotation(Dialog(tab="Shell Side",group="Inputs"));
      input SI.Area crossAreaEmpty_shell = 0.25*pi*(D_o_shell^2-D_i_shell^2) "Cross-sectional area of an empty shell (i.e., no tubes)"
        annotation(Dialog(tab="Shell Side",group="Inputs"));
      input SI.Length perimeterEmpty_shell = pi*(D_o_shell+D_i_shell) "Wetted perimeter of an empty shell (i.e., no tubes)"
        annotation(Dialog(tab="Shell Side",group="Inputs"));
      extends StraightPipeHX(
      surfaceArea_shell={if i ==1 then pi*D_o_tube*length_tube*nTubes else 0 for i in 1:nSurfaces_shell},
      final dimension_shell = 4*crossAreaNew_shell/perimeterNew_shell,
      final crossArea_shell=crossAreaNew_shell,
      final perimeter_shell=perimeterNew_shell);
      // Translate input parameters to best estimate of dimensions for closure models (i.e., flow and heat transfer models)
    protected
      Units.NonDim lengthRatio = length_tube/length_shell "Ratio of tube length to shell length";
      SI.Area crossAreaModded_tube = 0.25*pi*D_o_tube^2*nTubes*lengthRatio "Estimate of cross sectional area of tubes (exact if tubes are circular) with an unequal shell-tube length factor correction";
      SI.Length perimeterModded_tube = pi*D_o_tube*nTubes*lengthRatio "Wetted perimeter of tubes in shell with an unequal shell-tube length factor correction";
      SI.Area crossAreaNew_shell = crossAreaEmpty_shell-crossAreaModded_tube "Cross-sectional flow area of shell";
      SI.Length perimeterNew_shell = perimeterEmpty_shell + perimeterModded_tube "Wetted perimeter of shell";
    equation
      assert(crossAreaNew_shell > 0, "Cross flow area of tubes is greater than the area of the empty shell");
      annotation (Icon(coordinateSystem(preserveAspectRatio=false)), Diagram(
            coordinateSystem(preserveAspectRatio=false)));
    end ShellAndTubeHX;

    model CompactPlateHX
      input SI.Length height_tube=0.01 "Tube duct height"
        annotation (Dialog(group="Inputs"));
      input SI.Length height_shell=height_tube "Shell duct height"
        annotation (Dialog(group="Inputs"));
      input SI.Length width=0 "Duct width"
        annotation (Dialog(group="Inputs"));
      input SI.Length length=1.0 "Duct length"
        annotation (Dialog(group="Inputs"));
      extends StraightPipeHX(
        final nTubes=if plateStructure == "Tube-Shell-Tube" then 2
             elseif plateStructure == "Shell-Tube-Shell" then 1
             else 1,
        surfaceArea_tube={if i == 1 then (if plateStructure == "Tube-Shell-Tube" then width*
            length*(2*nTubes - 2)/nTubes elseif plateStructure == "Shell-Tube-Shell"
             then width*length*2 else width*length*(2*nTubes - 1)/nTubes) else 0 for i in 1:nSurfaces_tube},
        surfaceArea_shell={if i == 1 then (if plateStructure == "Shell-Tube-Shell" then width*
            length*(2*nShells - 2)/nShells elseif plateStructure == "Tube-Shell-Tube"
             then width*length*2 else width*length*(2*nShells - 1)/nShells) else 0 for i in 1:nSurfaces_shell},
        final dimension_tube=4*crossArea_tube/perimeter_tube,
        final crossArea_tube=width*height_tube,
        final perimeter_tube=2*width + 2*height_tube,
        final length_tube=length,
        final dimension_shell=4*crossArea_shell/perimeter_shell,
        final crossArea_shell=width*height_shell,
        final perimeter_shell=2*width + 2*height_shell,
        final length_shell=length);
      parameter String plateStructure="Tube-Shell" annotation (choices(
          choice="Tube-Shell-Tube",
          choice="Tube-Shell",
          choice="Shell-Tube-Shell"));
    //   parameter Real nChannels(min=2) = 2
    //     "# of overall channels (i.e., tube and shell)";
      final parameter Real nShells=if plateStructure == "Tube-Shell-Tube" then
          nTubes - 1 elseif plateStructure == "Shell-Tube-Shell" then nTubes + 1
           else nTubes "# of shell channels";
    //   extends PartialHeatExchanger(
    //     final nTubes=if plateStructure == "Tube-Shell-Tube" then ceil(nChannels/2)
    //          elseif plateStructure == "Shell-Tube-Shell" then floor(nChannels/2)
    //          else nChannels/2,
    //     surfaceArea_tubeSide=if plateStructure == "Tube-Shell-Tube" then width*
    //         length*(2*nTubes - 2)/nTubes elseif plateStructure == "Shell-Tube-Shell"
    //          then width*length*2 else width*length*(2*nTubes - 1)/nTubes,
    //     surfaceArea_shellSide=if plateStructure == "Shell-Tube-Shell" then width*
    //         length*(2*nShells - 2)/nShells elseif plateStructure == "Tube-Shell-Tube"
    //          then width*length*2 else width*length*(2*nShells - 1)/nShells,
    //     final use_Dimension_tube=false,
    //     final dimension_tube=4*crossArea_tube/perimeter_tube,
    //     final crossArea_tube=width*height_tube,
    //     final perimeter_tube=2*width + 2*height_tube,
    //     final length_tube=length,
    //     final use_Dimension_shell=false,
    //     final dimension_shell=4*crossArea_shell/perimeter_shell,
    //     final crossArea_shell=width*height_shell,
    //     final perimeter_shell=2*width + 2*height_shell,
    //     final length_shell=length);
    //
    //   final parameter Real nShells=if plateStructure == "Tube-Shell-Tube" then
    //       nTubes - 1 elseif plateStructure == "Shell-Tube-Shell" then nTubes + 1
    //        else nTubes "# of shell channels";
    //
    // equation
    //   if plateStructure == "Tube-Shell-Tube" or plateStructure == "Shell-Tube-Shell"
    //        then
    //     assert(nChannels > 2, "For plateStructure='Tube-Shell-Tube' or 'Shell-Tube-Shell' , nChannels must be > 2");
    //   elseif plateStructure == "Tube-Shell" then
    //     assert(rem(nChannels, 2) == 0, "For plateStructure='Tube-Shell', rem(nChannels,2) must be zero");
    //   end if;
      annotation (Icon(coordinateSystem(preserveAspectRatio=false)), Diagram(
            coordinateSystem(preserveAspectRatio=false)));
    end CompactPlateHX;

    model PrintedCircuitHX
      // wall thickness is based of squishing the channels to rectangles and then
      // taking the average of the remaining heights
      input SI.Length length=1.0 "HX length"
        annotation (Dialog(group="Inputs"));
      input SI.Length th_tube=0.01 "Tube duct thickness"
        annotation (Dialog(group="Inputs"));
      input SI.Length th_shell=th_tube "Shell duct thickness"
        annotation (Dialog(group="Inputs"));
        input SI.Length r_tube=th_tube/2 "Radius of tube channel" annotation (Dialog(group="Inputs"));
        input SI.Length r_shell=th_shell/2 "Radius of shell channels" annotation (Dialog(group="Inputs"));
        input SI.Length pitch_tube = 2*r_tube "Distance between tube channels" annotation (Dialog(group="Inputs"));
        input SI.Length pitch_shell = 2*r_shell "Distance between shell channels" annotation (Dialog(group="Inputs"));
      extends StraightPipeHX(
        final nTubes=if plateStructure == "Tube-Shell-Tube" then 2
             elseif plateStructure == "Shell-Tube-Shell" then 1
             else 1,
        surfaceArea_tube={if i == 1 then (if plateStructure == "Tube-Shell-Tube" then perimeter_tube*
            length*(2*nTubes - 2)/nTubes elseif plateStructure == "Shell-Tube-Shell"
             then perimeter_tube*length*2 else perimeter_tube*length*(2*nTubes - 1)/nTubes) else 0 for i in 1:nSurfaces_tube},
        surfaceArea_shell={if i == 1 then (if plateStructure == "Shell-Tube-Shell" then perimeter_shell*
            length*(2*nShells - 2)/nShells elseif plateStructure == "Tube-Shell-Tube"
             then perimeter_shell*length*2 else perimeter_shell*length*(2*nShells - 1)/nShells) else 0 for i in 1:nSurfaces_shell},
        final dimension_tube=4*crossArea_tube/perimeter_tube,
        final crossArea_tube=0.5*Modelica.Constants.pi*r_tube^2,
        final perimeter_tube=(2*r_tube+Modelica.Constants.pi*r_tube),
        final length_tube=length,
        final dimension_shell=4*crossArea_shell/perimeter_shell,
        final crossArea_shell=0.5*Modelica.Constants.pi*r_shell^2,
        final perimeter_shell=(2*r_shell+Modelica.Constants.pi*r_shell),
        final length_shell=length,
        final th_wall=CF_th_wall*0.5*((th_tube - 0.5*Modelica.Constants.pi*r_tube^2/pitch_tube) + (th_shell - 0.5*Modelica.Constants.pi*r_shell^2/pitch_shell)),
        final drs=fill(th_wall/nR,nR,nV));
      parameter String plateStructure="Tube-Shell" annotation (choices(
          choice="Tube-Shell-Tube",
          choice="Tube-Shell",
          choice="Shell-Tube-Shell"));
      parameter SIadd.NonDim CF_th_wall = 1.0 "Correction factor for scaling tube thickness";
      final parameter Real nShells=if plateStructure == "Tube-Shell-Tube" then
          nTubes - 1 elseif plateStructure == "Shell-Tube-Shell" then nTubes + 1
           else nTubes "# of shell channels";
    equation
      assert(pitch_tube >= 2*r_tube,"PlateCircuitHX pitch_tube is < r_tube");
      assert(pitch_shell >= 2*r_shell,"PlateCircuitHX pitch_shell is < r_shell");
      annotation (Icon(coordinateSystem(preserveAspectRatio=false)), Diagram(
            coordinateSystem(preserveAspectRatio=false)),
        Documentation(info="<html>
<p><img src=\"modelica://TRANSFORM/Resources/Images/Information/Geometry_PrintedCircuitHX.jpg\"/></p>
</html>"));
    end PrintedCircuitHX;
  end HeatExchanger;

  package Pipe_Wall
    extends TRANSFORM.Icons.VariantsPackage;
    partial model PartialPipeWithWall
      parameter Integer nR(min=1) = 1 "Number of nodes in wall r-direction";
      parameter Integer nZ(min=1) = 1 "Number of nodes in z-direction";
      input SI.Length r_inner "Wall inner radius"
        annotation (Dialog(group="Inputs: Wall"));
      input SI.Length ths_wall[nZ] "Specify wall thickness or drs"
        annotation (Dialog(group="Inputs: Wall"));
      input SI.Length drs[nR,nZ](each min=0) "Wall unit volume lengths of r-dimension"
        annotation (Dialog(group="Inputs: Wall"));
      input SI.Length dzs[nR,nZ](each min=0) "Wall unit volume lengths of z-dimension"
        annotation (Dialog(group="Inputs: Wall"));
      annotation (Icon(coordinateSystem(preserveAspectRatio=false)), Diagram(
            coordinateSystem(preserveAspectRatio=false)));
    end PartialPipeWithWall;

    model GenericPipe
      import TRANSFORM;
      import TRANSFORM.Math.fillArray_1D;
      extends
        TRANSFORM.Fluid.ClosureRelations.Geometry.Models.DistributedVolume_1D.GenericPipe;
      extends PartialPipeWithWall(
        final nZ=nV,
        r_inner=sum(surfaceAreas[1,:])/(sum(dlengths)/nZ*2*Modelica.Constants.pi),
        ths_wall=fill(0.01, nZ),
        drs=fillArray_1D(ths_wall/nR, nR),
        dzs=fillArray_1D(dlengths, nR));
      annotation (Icon(coordinateSystem(preserveAspectRatio=false)), Diagram(
            coordinateSystem(preserveAspectRatio=false)));
    end GenericPipe;

    model StraightPipe
      import TRANSFORM;
      import TRANSFORM.Math.fillArray_1D;
      extends
        TRANSFORM.Fluid.ClosureRelations.Geometry.Models.DistributedVolume_1D.StraightPipe;
      extends PartialPipeWithWall(
        final nZ=nV,
        r_inner = surfaceArea[1]/(length*2*Modelica.Constants.pi),
        final ths_wall=fill(th_wall, nZ),
        final drs=transpose(fillArray_1D(dr, nZ)),
        final dzs=fillArray_1D(dlengths, nR));
      input SI.Length th_wall = 0.01 "Wall thickness or specify dr"
        annotation (Dialog(group="Inputs: Wall"));
      input SI.Length dr[nR](each min=0) = fill(th_wall/nR,nR) "Wall unit volume lengths of r-dimension"
        annotation (Dialog(group="Inputs: Wall"));
      annotation (Icon(coordinateSystem(preserveAspectRatio=false)), Diagram(
            coordinateSystem(preserveAspectRatio=false)));
    end StraightPipe;

    model StandardPipe "StandardPipe | Uses NPS schedules"
      import TRANSFORM;
      import TRANSFORM.Math.fillArray_1D;
      extends
        TRANSFORM.Fluid.ClosureRelations.Geometry.Models.DistributedVolume_1D.StandardPipe;

      extends PartialPipeWithWall(
        final nZ=nV,
        r_inner = surfaceArea[1]/(length*2*Modelica.Constants.pi),
        final ths_wall=fill(nps.th_wall, nZ),
        final drs=transpose(fillArray_1D(dr, nZ)),
        final dzs=fillArray_1D(dlengths, nR));
        extends Icons.UnderConstruction;
      input SI.Length dr[nR](min=0) = fill(nps.th_wall/nR,nR) "Wall unit volume lengths of r-dimension"
        annotation (Dialog(group="Inputs: Wall"));
      annotation (Icon(coordinateSystem(preserveAspectRatio=false)), Diagram(
            coordinateSystem(preserveAspectRatio=false)));
    end StandardPipe;
  end Pipe_Wall;

  package Pipe_Wallx2
    extends TRANSFORM.Icons.VariantsPackage;
    partial model PartialPipeWithWall
      parameter Integer nR(min=1) = 1 "Number of nodes in wall r-direction";
      parameter Integer nR_2(min=1) = 1 "Number of nodes in wall r-direction";
      parameter Integer nZ(min=1) = 1 "Number of nodes in z-direction";
      input SI.Length r_inner "Wall inner radius"
        annotation (Dialog(group="Inputs: Wall"));
      input SI.Length ths_wall[nZ] "Specify wall thickness or drs"
        annotation (Dialog(group="Inputs: Wall"));
      input SI.Length ths_wall_2[nZ]=ths_wall "Specify wall thickness or drs"
        annotation (Dialog(group="Inputs: Wall"));
      input SI.Length drs[nR,nZ](min=0) "Wall unit volume lengths of r-dimension"
        annotation (Dialog(group="Inputs: Wall"));
      input SI.Length drs_2[nR_2,nZ](min=0) "Wall unit volume lengths of r-dimension"
        annotation (Dialog(group="Inputs: Wall"));
      input SI.Length dzs[nR,nZ](min=0) "Wall unit volume lengths of z-dimension"
        annotation (Dialog(group="Inputs: Wall"));
      input SI.Length dzs_2[nR_2,nZ](min=0) "Wall unit volume lengths of z-dimension"
        annotation (Dialog(group="Inputs: Wall"));
      annotation (Icon(coordinateSystem(preserveAspectRatio=false)), Diagram(
            coordinateSystem(preserveAspectRatio=false)));
    end PartialPipeWithWall;

    model GenericPipe
      import TRANSFORM;
      import TRANSFORM.Math.fillArray_1D;
      extends
        TRANSFORM.Fluid.ClosureRelations.Geometry.Models.DistributedVolume_1D.GenericPipe;
      extends PartialPipeWithWall(
        final nZ=nV,
        r_inner=sum(surfaceAreas[1,:])/(sum(dlengths)/nZ*2*Modelica.Constants.pi),
        ths_wall=fill(0.01, nZ),
        drs=fillArray_1D(ths_wall/nR, nR),
        drs_2=fillArray_1D(ths_wall_2/nR_2, nR_2),
        dzs=fillArray_1D(dlengths, nR),
        dzs_2=fillArray_1D(dlengths, nR_2));
      annotation (Icon(coordinateSystem(preserveAspectRatio=false)), Diagram(
            coordinateSystem(preserveAspectRatio=false)));
    end GenericPipe;

    model StraightPipe
      import TRANSFORM;
      import TRANSFORM.Math.fillArray_1D;
      extends
        TRANSFORM.Fluid.ClosureRelations.Geometry.Models.DistributedVolume_1D.StraightPipe;
      extends PartialPipeWithWall(
        final nZ=nV,
        r_inner = surfaceArea[1]/(length*2*Modelica.Constants.pi),
        final ths_wall=fill(th_wall, nZ),
        final ths_wall_2=fill(th_wall_2, nZ),
        final drs=transpose(fillArray_1D(dr, nZ)),
        final drs_2=transpose(fillArray_1D(dr_2, nZ)),
        final dzs=fillArray_1D(dlengths, nR),
        final dzs_2=fillArray_1D(dlengths, nR_2));
      input SI.Length th_wall = 0.01 "Wall thickness or specify dr"
        annotation (Dialog(group="Inputs: Wall"));
      input SI.Length th_wall_2 = th_wall "Wall thickness or specify dr"
        annotation (Dialog(group="Inputs: Wall"));
      input SI.Length dr[nR](min=0) = fill(th_wall/nR,nR) "Wall unit volume lengths of r-dimension"
        annotation (Dialog(group="Inputs: Wall"));
      input SI.Length dr_2[nR_2](min=0) = fill(th_wall_2/nR_2,nR_2) "Wall unit volume lengths of r-dimension"
        annotation (Dialog(group="Inputs: Wall"));
      annotation (Icon(coordinateSystem(preserveAspectRatio=false)), Diagram(
            coordinateSystem(preserveAspectRatio=false)));
    end StraightPipe;
  end Pipe_Wallx2;
end DistributedVolume_1D_ver1;
