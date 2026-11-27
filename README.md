\# Robotic Arm Motion Planning



MATLAB implementation of inverse kinematics, obstacle avoidance and trajectory optimization for a 3-link planar manipulator and a UR5 robotic arm.



Developed as part of ELL7100 – Mathematical Foundations for Learning and Control, IIT Delhi.



\## Methods



\- Jacobian-transpose gradient descent.

\- Artificial potential field-based obstacle avoidance.

\- UR5 joint trajectory optimization using `fmincon`.



\## Usage



\- `final\_fig.m` – Planar arm simulation and result generation.

\- `urdf\_run\_gd.m` – UR5 inverse kinematics.

\- `optimiser.m` – UR5 trajectory optimization without obstacles.



The UR5 simulations require Robotics System Toolbox, Optimization Toolbox and the UR5 URDF model. The optimizer requires an imported robot and a goal joint configuration `qf`.



\## Results



!\[Error convergence](results/fig\_error\_vs\_iteration.png)



\[UR5 Simulation Video](results/ur5\_no\_obstacle\_traj.mp4) | \[Project Report](docs/project\_report.pdf)



\## Contributors



\- Muhammed Aslam A

\- Durgesh Singh

\- Govind U

\- S A Yogeswari

