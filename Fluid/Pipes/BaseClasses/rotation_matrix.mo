within TRANSFORM.Fluid.Pipes.BaseClasses;
function rotation_matrix
  "Compute rotated coordinates for inlet and outlet using Euler angles (roll, pitch, yaw) from para_list."
  input Real para_list[18]
    "Parameter list: roll=para_list[4], pitch=para_list[5], yaw=para_list[6]";
  input Real initial_coord_inlet[3] "Initial coordinate vector for inlet";
  input Real initial_coord_outlet[3] "Initial coordinate vector for outlet";
  output Real cal_coord_inlet[3] "Calculated rotated coordinate for inlet";
  output Real cal_coord_outlet[3] "Calculated rotated coordinate for outlet";

protected
  Real alpha "Roll angle (x-axis) = para_list[4]";
  Real beta  "Pitch angle (y-axis) = para_list[5]";
  Real gamma "Yaw angle (z-axis) = para_list[6]";
  Real R_x[3,3], R_y[3,3], R_z[3,3];
  Real M_t[3,3] "Final rotation matrix";

algorithm
  alpha := para_list[4];
  beta  := para_list[5];
  gamma := para_list[6];

  // --- Roll (x축 회전) ---
  R_x[1,1] := 1;     R_x[1,2] := 0;          R_x[1,3] := 0;
  R_x[2,1] := 0;     R_x[2,2] := cos(alpha); R_x[2,3] := -sin(alpha);
  R_x[3,1] := 0;     R_x[3,2] := sin(alpha); R_x[3,3] := cos(alpha);

  // --- Pitch (y축 회전) ---
  R_y[1,1] := cos(beta);  R_y[1,2] := 0;  R_y[1,3] := sin(beta);
  R_y[2,1] := 0;          R_y[2,2] := 1;  R_y[2,3] := 0;
  R_y[3,1] := -sin(beta); R_y[3,2] := 0;  R_y[3,3] := cos(beta);

  // --- Yaw (z축 회전) ---
  R_z[1,1] := cos(gamma); R_z[1,2] := -sin(gamma); R_z[1,3] := 0;
  R_z[2,1] := sin(gamma); R_z[2,2] := cos(gamma);  R_z[2,3] := 0;
  R_z[3,1] := 0;          R_z[3,2] := 0;           R_z[3,3] := 1;

  // --- 최종 회전행렬 (Yaw→Pitch→Roll) ---
  M_t := R_z * R_y * R_x;

  cal_coord_inlet  := M_t * initial_coord_inlet;
  cal_coord_outlet := M_t * initial_coord_outlet;

  annotation (
    Documentation(info="
This function constructs a 3D rotation matrix from Euler angles 
(Roll about x-axis, Pitch about y-axis, Yaw about z-axis), which 
are provided in para_list[4:6]. The final rotation matrix is 
built as M = Rz(yaw) * Ry(pitch) * Rx(roll).

The calculated matrix is applied to the inlet and outlet initial 
coordinate vectors to obtain their rotated positions after 6-DOF 
motion.

**para_list definition (indices 1–18):**
1.  x  : Reference coordinate (global X) [m]  
2.  y  : Reference coordinate (global Y) [m]  
3.  z  : Reference coordinate (global Z) [m]  
4.  θx : Roll angle about x-axis [rad]  
5.  θy : Pitch angle about y-axis [rad]  
6.  θz : Yaw angle about z-axis [rad]  
7.  ux : Translational velocity, x-component [m/s]  
8.  uy : Translational velocity, y-component [m/s]  
9.  uz : Translational velocity, z-component [m/s]  
10. Ωx : Angular velocity about x (roll rate) [rad/s]  
11. Ωy : Angular velocity about y (pitch rate) [rad/s]  
12. Ωz : Angular velocity about z (yaw rate) [rad/s]  
13. ax : Translational acceleration, x-component [m/s²]  
14. ay : Translational acceleration, y-component [m/s²]  
15. az : Translational acceleration, z-component [m/s²]  
16. βx : Angular acceleration about x (roll accel.) [rad/s²]  
17. βy : Angular acceleration about y (pitch accel.) [rad/s²]  
18. βz : Angular acceleration about z (yaw accel.) [rad/s²]  

- (input) para_list[18] 
- para_list[4] = roll angle α (rad)
- para_list[5] = pitch angle β (rad)
- para_list[6] = yaw angle γ (rad)
- (input) initial_coord_inlet = 3D vector before rotation
- (input) initial_coord_outlet = 3D vector before rotation
- (output) cal_coord_inlet = rotated inlet coordinates
- (output) cal_coord_outlet = rotated outlet coordinates
"));
end rotation_matrix;
