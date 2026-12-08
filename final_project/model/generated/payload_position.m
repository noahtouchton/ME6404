function Qpos = payload_position(in1,in2)

l = in1(2,:);
phi = in1(4,:);
psi = in1(5,:);
th = in1(3,:);
x = in1(1,:);
t2 = cos(psi);
t3 = cos(th);
t4 = sin(phi);
t5 = sin(psi);
t6 = sin(th);
t7 = l.*t2.*t4;
t8 = t7+x;
Qpos = [t3.*t8-l.*t5.*t6;t6.*t8+l.*t3.*t5;-l.*t2.*cos(phi)];
end
