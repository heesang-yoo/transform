within TRANSFORM.Fluid.Pipes;
model GenericPipe_MultiTransferSurface_test3
    " 6자운동 반영 상속 "

  extends GenericPipe_MultiTransferSurface_ver2(
    g_eff   = a_flow,
    g_effFM = a_flow_FM);

  /************************************************************
  * 1️. 기본 좌표 설정
  ************************************************************/
  input Real initial_coord_inlet[3]  = {0, 0, 0}
    "Initial coordinate of pipe inlet [m]" annotation(Dialog(tab="Coordinate"));
  input Real initial_coord_outlet[3] = {0, 0, geometry.length}
    "Initial coordinate of pipe outlet [m]" annotation(Dialog(tab="Coordinate"));

  Real cal_coord_inlet[3]  "Updated inlet coordinates after 6-DOF motion";
  Real cal_coord_outlet[3] "Updated outlet coordinates after 6-DOF motion";

  Real coord[nV,3]   "Coordinates of internal nodes along the pipe";
  Real coord_j[nV+1,3] "Coordinates of junctions (between flow segments)";

  /************************************************************
  * 2️. 6-DOF 운동 파라미터
  ************************************************************/
  input Real para_list[18] = zeros(18)
    "[1–3]: pos, [4–6]: angles, [7–9]: vel, [10–12]: ω, [13–15]: a, [16–18]: β"    annotation(Dialog(
  tab="Coordinate",
  group="6-DOF Motion Parameters"));

  // Translation [m]
  Real x = para_list[1];
  Real y = para_list[2];
  Real z = para_list[3];

  // Rotation angles [rad]
  Real theta_x = para_list[4];
  Real theta_y = para_list[5];
  Real theta_z = para_list[6];

  // Linear velocities [m/s]
  Real u_x = para_list[7];
  Real u_y = para_list[8];
  Real u_z = para_list[9];

  // Angular velocities [rad/s]
  Real omega_x = para_list[10];
  Real omega_y = para_list[11];
  Real omega_z = para_list[12];

  // Linear accelerations [m/s²]
  Real a_x = para_list[13];
  Real a_y = para_list[14];
  Real a_z = para_list[15];

  // Angular accelerations [rad/s²]
  Real beta_x = para_list[16];
  Real beta_y = para_list[17];
  Real beta_z = para_list[18];

  /************************************************************
  * 3️. 계산 변수
  ************************************************************/
  // For Energy Balance
  SI.Acceleration a_t[nV,3]      "Total acceleration at each node (incl. gravity)";
  SI.Acceleration a_flow[nV]     "Flow-direction acceleration at nodes";
  // For Momentum Balance
  SI.Acceleration a_t_j[nV+1,3]  "Total acceleration at each junction (incl. gravity)";
  SI.Acceleration a_flow_j[nV+1] "Flow-direction acceleration at junctions";
  SI.Acceleration a_flow_FM[nFMDistributed]
    "Acceleration passed to flow model (depends on exposeState)";
  Real flow_vector[3] "Unit vector from inlet to outlet";

equation
  /************************************************************
  * 4️. 6-DOF 회전 적용 후 좌표 갱신
  ************************************************************/
  (cal_coord_inlet, cal_coord_outlet) =
    TRANSFORM.Fluid.Pipes.BaseClasses.rotation_matrix(
      para_list,
      initial_coord_inlet,
      initial_coord_outlet);

  /************************************************************
  * 5️. 파이프 방향벡터 계산
  ************************************************************/
  flow_vector = (cal_coord_outlet - cal_coord_inlet)
              / Modelica.Math.Vectors.norm(cal_coord_outlet - cal_coord_inlet);

  /************************************************************
  * 6️. Node별 좌표 및 등가가속도 계산 (For Energy Balance)
  ************************************************************/
  for i in 1:nV loop
    // Node 좌표 (선형보간)
    coord[i,1] = ((-1 + 2*i)*cal_coord_outlet[1] + (2*nV + 1 - 2*i)*cal_coord_inlet[1])/(2*nV);
    coord[i,2] = ((-1 + 2*i)*cal_coord_outlet[2] + (2*nV + 1 - 2*i)*cal_coord_inlet[2])/(2*nV);
    coord[i,3] = ((-1 + 2*i)*cal_coord_outlet[3] + (2*nV + 1 - 2*i)*cal_coord_inlet[3])/(2*nV);

    // 6-DOF total acceleration at node i
    a_t[i,1] = (omega_y^2 + omega_z^2)*coord[i,1]
              + (-omega_x*omega_y + beta_z)*coord[i,2]
              + (-omega_x*omega_z - beta_y)*coord[i,3]
              - 2*(omega_y*u_z - omega_z*u_y)
              - a_x;

    a_t[i,2] = (omega_x^2 + omega_z^2)*coord[i,2]
              + (-omega_y*omega_z + beta_x)*coord[i,3]
              + (-omega_x*omega_y - beta_z)*coord[i,1]
              - 2*(omega_z*u_x - omega_x*u_z)
              - a_y;

    a_t[i,3] = (omega_x^2 + omega_y^2)*coord[i,3]
              + (-omega_x*omega_z + beta_y)*coord[i,1]
              + (-omega_y*omega_z - beta_x)*coord[i,2]
              - 2*(omega_x*u_y - omega_y*u_x)
              - a_z
              + Modelica.Constants.g_n;

    // Flow 방향 성분
    a_flow[i] = sum(a_t[i,j]*flow_vector[j] for j in 1:3);
  end for;

  /************************************************************
  * 7️. Junction별 등가가속도 계산 (For Momentum Balance)
  ************************************************************/
  for i in 1:(nV+1) loop
    coord_j[i,1] = ((i-1)*cal_coord_outlet[1] + (nV+1-i)*cal_coord_inlet[1])/nV;
    coord_j[i,2] = ((i-1)*cal_coord_outlet[2] + (nV+1-i)*cal_coord_inlet[2])/nV;
    coord_j[i,3] = ((i-1)*cal_coord_outlet[3] + (nV+1-i)*cal_coord_inlet[3])/nV;

    a_t_j[i,1] = (omega_y^2 + omega_z^2)*coord_j[i,1]
                + (-omega_x*omega_y + beta_z)*coord_j[i,2]
                + (-omega_x*omega_z - beta_y)*coord_j[i,3]
                - 2*(omega_y*u_z - omega_z*u_y)
                - a_x;

    a_t_j[i,2] = (omega_x^2 + omega_z^2)*coord_j[i,2]
                + (-omega_y*omega_z + beta_x)*coord_j[i,3]
                + (-omega_x*omega_y - beta_z)*coord_j[i,1]
                - 2*(omega_z*u_x - omega_x*u_z)
                - a_y;

    a_t_j[i,3] = (omega_x^2 + omega_y^2)*coord_j[i,3]
                + (-omega_x*omega_z + beta_y)*coord_j[i,1]
                + (-omega_y*omega_z - beta_x)*coord_j[i,2]
                - 2*(omega_x*u_y - omega_y*u_x)
                - a_z
                + Modelica.Constants.g_n;

    a_flow_j[i] = sum(a_t_j[i,j]*flow_vector[j] for j in 1:3);
  end for;

  /************************************************************
  * 8️. exposeState 조건에 따른 flow model 입력 정리
  ************************************************************/
  if exposeState_a and exposeState_b then
    a_flow_FM = a_flow_j[2:nV];
  elseif exposeState_a and not exposeState_b then
    a_flow_FM = a_flow_j[2:nV+1];
  elseif not exposeState_a and exposeState_b then
    a_flow_FM = a_flow_j[1:nV];
  else
    a_flow_FM = a_flow_j[1:nV+1];
  end if;

                                                                          annotation(Dialog(
    tab="Coordinate",
    group="6-DOF Motion Parameters",
    comment="
    [1–3] : Position (x, y, z)
    [4–6] : Rotation angles (Roll, Pitch, Yaw)
    [7–9] : Linear velocity (u_x, u_y, u_z)
    [10–12] : Angular velocity (ω_x, ω_y, ω_z)
    [13–15] : Linear acceleration (a_x, a_y, a_z)
    [16–18] : Angular acceleration (β_x, β_y, β_z)
    "));
end GenericPipe_MultiTransferSurface_test3;
