figure(1)
x1=real(x1); 
y1=real(y1);
hold on
plot(x1(1),y1(1),'ob','MarkerSize',10)
plot(x1,y1,'-b','LineWidth',1)
plot(xL1,0,'*b','MarkerSize',10)

title("Lissajous curves")
xlabel('Eta')
ylabel('Neta')
%zlabel('Zeta')
axis equal
axis([min(x1)-0.02 max(x1)+0.02 min(y1)-0.01 max(y1)+0.01])
grid on
box on

