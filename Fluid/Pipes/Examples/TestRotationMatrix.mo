within TRANSFORM.Fluid.Pipes.Examples;
model TestRotationMatrix
  import Modelica.Utilities.Streams.print;
  import TRANSFORM.Fluid.Pipes.BaseClasses.rotation_matrix;

  Real para_list[18];
  Real inlet0[3]  = {1,0,0};
  Real outlet0[3] = {0,1,0};
  Real inlet_rot[3];
  Real outlet_rot[3];

algorithm
  // para_list 초기화
  para_list := zeros(18);
  para_list[4] := Modelica.Constants.pi/2; // roll
  para_list[5] := 0;
  para_list[6] := 0;

  // 함수 호출
  (inlet_rot, outlet_rot) := rotation_matrix(para_list, inlet0, outlet0);

  // 출력
  when initial() then
    print("inlet_rot:  " + String(inlet_rot[1]) + "," + String(inlet_rot[2]) + "," + String(inlet_rot[3]));
    print("outlet_rot: " + String(outlet_rot[1]) + "," + String(outlet_rot[2]) + "," + String(outlet_rot[3]));
  end when;

end TestRotationMatrix;
