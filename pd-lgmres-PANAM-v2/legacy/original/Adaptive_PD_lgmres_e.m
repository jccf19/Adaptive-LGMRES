%modificado por jccf octubre 2018 - Octave
%
%This is a basic gmres program with restart
%Inputs include A,x0,b,m,tol
              %A-LGMRES(m,d,l)

function [xsol, lastcycle, time, logres]=Adaptive_PD_lgmres_e(A,b,itermax,alpha,delta,mApd,dApd,lApd, epsilon, tolerance)
tic;         %Time Control
%load wang4.mat; load b_wang4.mat;
tol=tolerance;
%opts.tol=  tol;
opts.tol=tol;
maxit=itermax;
%maxit=1000;
%A=Problem.A;
%b=Problem.b;
%b=ones(size(A,1),1);
x0=zeros(size(A,1),1);
m=mApd;
d=dApd;
l=lApd;
%s = m + d +l;
%ST=s;
n=size (A,1);
minitial=m;
mstep=1;
mmin=1;
mmax=n;
%  alpha=2;
%  delta=0.4444;
%  epsilon=0.01;
 norm_y=1-epsilon;


flag=0;
restart=1;
r=b;
res(1,:)=norm(r);
beta= res(1,1);
logres(1,:)= 1; %because norm(r)/norm(ro)=1
iter(1,:)=restart;
miteracion(1,1)=m;
%Preallocating for speed
w=zeros(n,m+d);
z=zeros(n,1);
h=zeros(m+1,m);
v=zeros(n,m+1);
ii=1; %Para matriz z
kd=0;
kl=0;
flag_stagnation=0;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    v(:,1)=r/beta;
        for j=1:m                       %modified gram schmidt--Arnoldi
            w(:,j)=A*v(:,j);
            for i=1:j
                h(i,j)=w(:,j)'*v(:,i);
                w(:,j)=w(:,j)-h(i,j)*v(:,i);
            end
            h(j+1,j)=norm(w(:,j));
            if h(j+1,j)==0
                m=j;
                h2=zeros(m+1,m);
                for k=1:m
                    h2(:,k)=h(:,k);
                end
                h=h2;
            else
                v(:,j+1)=w(:,j)/h(j+1,j);
            end
        end
%         H0=h;
%         hs=h;
        g=zeros(m+1,1);
        g(1,1)=beta;
        for j=1:m                       %plane rotations (QR decompostion)
            P=eye(m+1);
            sin=h(j+1,j)/(sqrt(h(j+1,j)^2 + h(j,j)^2));
            cos=h(j,j)/(sqrt(h(j+1,j)^2 + h(j,j)^2));
            P(j,j)=cos;
            P(j+1,j+1)=cos;
            P(j,j+1)=sin;
            P(j+1,j)=-sin;
            h=P*h;
            g=P*g;
        end
        R=zeros(m,m);
        G=zeros(m,1);
        V=zeros(n,m);
        for k=1:m
            G(k)=g(k);
            V(:,k)=v(:,k);
            for i=1:m
                R(k,i)=h(k,i);
            end
        end
        minimizer=R\G;
        Z=V*minimizer;
        xm=x0+Z;
        x0=xm;
        %res(restart+1,:)=abs(g(m+1,1));
        iter(restart+1,:)=restart+1;
        logres(size(logres,1)+1,:)=abs(g(m+1,1)/res(1,1));

        %Calculo de z(k) para iteración 1
        z(:,ii)= Z;
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
     if   logres(size(logres,1),1)/logres(size(logres,1)-1,1) >=  norm_y
        flag_stagnation=1;
     end

while flag==0
     if flag_stagnation==0 % no hay estancamiento
        miteracion(size( miteracion,1)+1,:)=m;
        kl=kl+1;
        r=b-A*x0;
        beta=norm(r);
        v(:,1)=r/beta;
            if ii<=lApd
                l=ii;
                ii=ii+1;
            end
            s=m+l;
            h=zeros(s+1,s);
            for j=1:s                       %modified gram schmidt--Arnoldi
                    if j<=m
                        w(:,j)=A*v(:,j);
                    else
                        w(:,j)=A*z(:,l-(j-m-1));
                    end
                for i=1:j
                    h(i,j)=w(:,j)'*v(:,i);
                    w(:,j)=w(:,j)-h(i,j)*v(:,i);
                end
                h(j+1,j)=norm(w(:,j));
                if h(j+1,j)==0
                    s=j;
                    h2=zeros(s+1,s);    %VERIFICAR!!!...
                    for k=1:s
                        h2(:,k)=h(:,k);
                    end
                    h=h2;
                else
                v(:,j+1)=w(:,j)/h(j+1,j);
                end
            end
            g=zeros(s+1,1);
            g(1,1)=beta;
            for j=1:s                       %plane rotations (QR decompostion)
                P=eye(s+1);
                sin=h(j+1,j)/(sqrt(h(j+1,j)^2 + h(j,j)^2));
                cos=h(j,j)/(sqrt(h(j+1,j)^2 + h(j,j)^2));
                P(j,j)=cos;
                P(j+1,j+1)=cos;
                P(j,j+1)=sin;
                P(j+1,j)=-sin;
                h=P*h;
                g=P*g;
            end
            R=zeros(s,s);
            G=zeros(s,1);
            V=zeros(n,s);
            for k=1:s
                G(k)=g(k);
                V(:,k)=v(:,k);
                for i=1:s
                    R(k,i)=h(k,i);
                end
            end
            for k=m+1:s
                V(:,k)=z(:,l-(k-m-1));
            end
            minimizer=R\G;
    else  %si hay estancamiento

%             if iter(size(iter,1),:) ~=1
                [miter]=pdrule(m,minitial,mmin,res,iter(size(iter,1),:),mstep, mmax,alpha, delta); %cab
                m=real(miter(1,1));
                minitial=miter(1,2);
%             else
%                 m=minitial;
%             end
            miteracion(size( miteracion,1)+1,:)=m;
%             Ap(size(Ap,1)+1,:)=miter(1,3);
%             Ad(size(Ad,1)+1,:)=miter(1,4);


           % V=[];
            kd=kd+1;
           % minimizer=[];
            v=[];
            r=b-A*x0;
            beta=norm(r);
            v(:,1)=r/beta;
%            P=[];
%            h=[];
           s=m+d;
           h=zeros(s+1,s);
           for j=1:s                       %modified gram schmidt--Arnoldi
               if j<=m
                    w(:,j)=A*v(:,j);
               end
               if j>=m+1 &&  j<=m+d
                    w(:,j)=A*dy(:,j-m);
               end
               for i=1:j
                    h(i,j)=w(:,j)'*v(:,i);
                    w(:,j)=w(:,j)-h(i,j)*v(:,i);
               end
               h(j+1,j)=norm(w(:,j));
               if h(j+1,j)==0
                    s=j;
                    h2=zeros(s+1,s);
                    for k=1:s
                        h2(:,k)=h(:,k);
                    end
                    h=h2;
               else
                    v(:,j+1)=w(:,j)/h(j+1,j);
               end
           end
%            H0=h;
%            hs=h;
           g=zeros(s+1,1);
           g(1,1)=beta;
           for j=1:s                       %plane rotations (QR decompostion)
                P=eye(s+1);
                sin=h(j+1,j)/(sqrt(h(j+1,j)^2 + h(j,j)^2));
                cos=h(j,j)/(sqrt(h(j+1,j)^2 + h(j,j)^2));
                P(j,j)=cos;
                P(j+1,j+1)=cos;
                P(j,j+1)=sin;
                P(j+1,j)=-sin;
                h=P*h;
                g=P*g;
           end
           R=zeros(s,s);
           G=zeros(s,1);
           V=zeros(n,s);
           for k=1:s
                G(k)=g(k);
                V(:,k)=v(:,k);
                for i=1:s
                    R(k,i)=h(k,i);
                end
           end

           minimizer=R\G;
           for k=m+1:s
                V(:,k)=dy(:,k-m);
           end
    end
%end
        %minimizer=R\G;
        aux=V*minimizer;
        xm=x0+ aux;
        %res(restart+1,:)=abs(g(m+1,1));
        res(restart+1,:)=norm(b-A*xm);
        iter(restart+1,:)=restart+1;
        logres(size(logres,1)+1,:)=norm(b-A*xm)/res(1,1);
        x0=xm;
        if logres(size(logres,1),:) <tol  || size(logres,1)==maxit    %empleando última componente de g como residuo
             flag=1;
            % residuo= norm(b-A*xm)/res(1,1);
        else
            x0=xm;                        %update and restart
            restart=restart+1;
        end
        %Calculo de z(k)
       % z(:,size(z,2)+1)= aux;

    %if norm(aux) <=  norm_y
     if   logres(size(logres,1),1)/logres(size(logres,1)-1,1) >=  norm_y
        flag_stagnation=1;
        %%%%%%%%%%%%%%%%%%%%Compute the harmonic Ritz vectors
        W=V(1:n,1:s);
        Fold=W'*A'*W;
        gf=R'*R;
        opts.v0=ones(size(Fold,1),1);
        %gf=hs'*hs;
        %gf=W'*A'*A*W;
        %df=Fold\gf;
        %if size(logres,1)>3
        %    opts.v0=abs(E2(:,3));
        %else
        %    opts.v0= rand(s,1);
        %end

        E=zeros(s,d);
        D=zeros(d,1);
        %[E,D2]=eigs(df,d,'SM', opts);
        [E2,D2]=eigs(Fold,gf,d,'LM',opts);
        for pq=1:d
            D(pq,1)=abs(D2(pq,pq));
        end
        [~,I]=sort(D,1);
        for qq=1:d
            E(:,qq)=E2(:,I(qq,1));
        end
        dy0= V*E;
        dy=zeros(n,1);
        %%%% if dy0 is complex%%%%%%%%%%%%%%%%%%
            if isreal(dy0)==0
                ij=1; jj=0;
                while size(dy,2)<=d && ij <=d
                    if isreal(dy0(:,ij))==0 && norm(real(dy0(:,ij)))>0
                        dy(:,jj+1)= real(dy0(:,ij)); jj=size(dy,2);
                        if ij <=d
                            dy(:,jj+1)= abs(imag(dy0(:,ij)))*sqrt(1); jj=size(dy,2);
                            if ij <d
                                if dy0(:,ij)== conj(dy0(:,ij+1))
                                    ij=ij+2;
                                else
                                    ij=ij+1;
                                end
                            end
                        end
                    else
                        dy(:,jj+1)= dy0(:,ij);
                        ij=ij+1;
                        jj=size(dy,2);
                    end
                end
            else
                dy=dy0;
            end

    else

        flag_stagnation=0;
%                 Z=z;
%         if l==1
%             z=aux;
%         else
%             for j=2:l
%                 z(:,1)=[];
%                 z(:,j-1)=Z(:,j);
%             end
%             z(:,l)=aux;
%
%         end
%
    end
        Z=z;
%         if l==1
%             z=aux;
%         end
%         if size(Z,2) > l
%             for j=2:l
%                 z(:,1)=[];
%                 z(:,j-1)=Z(:,j);
%             end
%             z(:,l)=aux;
%
%         end
        if size(z,2)<lApd
            z(:,size(z,2)+1)=aux;
        else
            for j=2:lApd
                z(:,j-1)=Z(:,j);
            end
                z(:,lApd)=aux;
        end
end %end of while flag
xsol=xm;
tiempo=toc;     %Imprime tiempo de ejecucion
%figure(1)
%subplot(1,1,1);
lastcycle=size(logres,1);
time= tiempo;

%semilogy(logres,color)
%legend(['A-PD-LGMRES-E(28,2,2); cycle= ', num2str(lastcycle),'; t= ', num2str(tiempo),' s.'],'Location','SouthOutside');

%  title(Name_Matrix);
% title(color);
% xlabel('Number of Restart Cycle');ylabel('|rj|/|r0|');
% legend(['PD-GMRES(27,alpha_{P}=', num2str(alpha0),',alpha_{D}=', num2str(delta0),'), t= ', num2str(tiempo)],'Location','Best');
%title(['Example 2.2 - Complementary cycles of GMRES. Nl=', num2str(Nl),'; delta=', num2str(dl)])
 %hold on
%   figure(2)
% subplot(1,1,1);
%    plot(miteracion,color)
%   xlabel('Number of restart cycles');ylabel('m, restart parameters');
%    hold on



