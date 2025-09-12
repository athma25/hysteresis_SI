clear all
close all hidden

dat=readtable('fert_data','VariableNamingRule','preserve');

pots=unique(dat.Pot);	% Pot names

np=length(pots);	% Number of pots

%%NO2
% Data wrangling
no2_dat=NaN(9,2,20); %NO2 values going forward and backward 
xf=[0:25:100 75 50 25 0];
xb=[100 75 50 25 0 25 50 75 100];
for i=1:5
	temp=dat.NO2(matches(dat.Pot,pots(21:40))+matches(dat.Direction,"F")+(dat.CaNO3==xf(i))==3)';
	tl=length(temp);
	no2_dat(i,1,1:tl)=temp;
	temp=dat.NO2(matches(dat.Pot,pots(1:20))+matches(dat.Direction,"B")+(dat.CaNO3==xb(i))==3)';
	tl=length(temp);
	no2_dat(i,2,1:tl)=temp;
end
for i=6:9
	temp=dat.NO2(matches(dat.Pot,pots(21:40))+matches(dat.Direction,"B")+(dat.CaNO3==xf(i))==3)';
	tl=length(temp);
	no2_dat(i,1,1:tl)=temp;
	temp=dat.NO2(matches(dat.Pot,pots(1:20))+matches(dat.Direction,"F")+(dat.CaNO3==xb(i))==3)';
	tl=length(temp);
	no2_dat(i,2,1:tl)=temp;
end

no2_sum=NaN(9,2,3);
for i=1:9
	no2_sum(i,1,1)=mean(no2_dat(i,1,:),"omitnan");
	temp=squeeze(no2_dat(i,1,~isnan(squeeze(no2_dat(i,1,:)))));
	no2_sum(i,1,2:3)=bootci(999,@mean,temp); 
	no2_sum(i,2,1)=mean(no2_dat(i,2,:),"omitnan");
	temp=squeeze(no2_dat(i,2,~isnan(squeeze(no2_dat(i,2,:)))));
	no2_sum(i,2,2:3)=bootci(999,@mean,temp);
end

% Pertubation
x_pert=[56.25 43.75];
jit=[-2; 0; 2];

no2_pert=NaN(3,3,2); %First row - init, Second row - final for right pert, Third row- final for left pert; Columns y perts; Third index - 1 for week 4 and 2 for 
no2_pert(1,1,1)=0.25*no2_sum(3,1,1)+0.75*no2_sum(3,2,1);
no2_pert(1,2,1)=0.5*no2_sum(3,1,1)+0.5*no2_sum(3,2,1);
no2_pert(1,3,1)=0.75*no2_sum(3,1,1)+0.25*no2_sum(3,2,1);
no2_pert(1,1,2)=0.25*no2_sum(7,1,1)+0.75*no2_sum(7,2,1);
no2_pert(1,2,2)=0.5*no2_sum(7,1,1)+0.5*no2_sum(7,2,1);
no2_pert(1,3,2)=0.75*no2_sum(7,1,1)+0.25*no2_sum(7,2,1);

no2_pert(2,1,1)=mean(dat.NO2((dat.Week==4)+matches(dat.Y,"25F/75B")+(dat.CaNO3==x_pert(1))==3));
no2_pert(2,2,1)=mean(dat.NO2((dat.Week==4)+matches(dat.Y,"50F/50B")+(dat.CaNO3==x_pert(1))==3));
no2_pert(2,3,1)=mean(dat.NO2((dat.Week==4)+matches(dat.Y,"75F/25B")+(dat.CaNO3==x_pert(1))==3));
no2_pert(3,1,1)=mean(dat.NO2((dat.Week==4)+matches(dat.Y,"25F/75B")+(dat.CaNO3==x_pert(2))==3));
no2_pert(3,2,1)=mean(dat.NO2((dat.Week==4)+matches(dat.Y,"50F/50B")+(dat.CaNO3==x_pert(2))==3));
no2_pert(3,3,1)=mean(dat.NO2((dat.Week==4)+matches(dat.Y,"75F/25B")+(dat.CaNO3==x_pert(2))==3));

no2_pert(2,1,2)=mean(dat.NO2((dat.Week==8)+matches(dat.Y,"25F/75B")+(dat.CaNO3==x_pert(1))==3));
no2_pert(2,2,2)=mean(dat.NO2((dat.Week==8)+matches(dat.Y,"50F/50B")+(dat.CaNO3==x_pert(1))==3));
no2_pert(2,3,2)=mean(dat.NO2((dat.Week==8)+matches(dat.Y,"75F/25B")+(dat.CaNO3==x_pert(1))==3));
no2_pert(3,1,2)=mean(dat.NO2((dat.Week==8)+matches(dat.Y,"25F/75B")+(dat.CaNO3==x_pert(2))==3));
no2_pert(3,2,2)=mean(dat.NO2((dat.Week==8)+matches(dat.Y,"50F/50B")+(dat.CaNO3==x_pert(2))==3));
no2_pert(3,3,2)=mean(dat.NO2((dat.Week==8)+matches(dat.Y,"75F/25B")+(dat.CaNO3==x_pert(2))==3));

% Figures
fig1=figure('Position',[100 100 750 900]);
subplot(3,2,1);
ax1=gca;
ax1.FontSize=15;
cmap=lines(4);
xlim([0 100]);
ylim([-0.1 2.5]);
xticks(0:25:100);
arrow([xf(1:2)' squeeze(no2_sum(1:2,1,1))],[xf(2:3)' squeeze(no2_sum(2:3,1,1))],'Width',4);
arrow([xb(1:2)' squeeze(no2_sum(1:2,2,1))],[xb(2:3)' squeeze(no2_sum(2:3,2,1))],'Width',1);
hold 'on'
patch([xf(1:3) fliplr(xf(1:3))],[squeeze(no2_sum(1:3,1,2))' fliplr(squeeze(no2_sum(1:3,1,3))')],cmap(1,:),'FaceAlpha',0.3,'EdgeColor','none');
patch([xb(1:3) fliplr(xb(1:3))],[squeeze(no2_sum(1:3,2,2))' fliplr(squeeze(no2_sum(1:3,2,3))')],cmap(2,:),'FaceAlpha',0.3,'EdgeColor','none');
arrow([x_pert(1)*ones(3,1)+jit no2_pert(1,:,1)'],[x_pert(1)*ones(3,1)+jit no2_pert(2,:,1)'],'Width',0.1);
arrow([x_pert(2)*ones(3,1)+jit no2_pert(1,:,1)'],[x_pert(2)*ones(3,1)+jit no2_pert(3,:,1)'],'Width',0.1);
hold 'off'
box 'on'
myTxtFmt(ylabel('NO_2^- (mg/l)'),20,0);
myTxtFmt(title('Week 3-4','FontWeight','normal'),20,0);

subplot(3,2,2)
ax2=gca;
ax2.FontSize=15;%subplot('Position',[0.4 0.15 0.23 0.72])
xlim([0 100]);
ylim([-0.1 2.5]);
xticks(0:25:100);
arrow([xf(5:6)' squeeze(no2_sum(5:6,1,1))],[xf(6:7)' squeeze(no2_sum(6:7,1,1))],'Width',1);
arrow([xb(5:6)' squeeze(no2_sum(5:6,2,1))],[xb(6:7)' squeeze(no2_sum(6:7,2,1))],'Width',4);
hold 'on'
patch([xf(5:7) fliplr(xf(5:7))],[squeeze(no2_sum(5:7,1,2))' fliplr(squeeze(no2_sum(5:7,1,3))')],cmap(1,:),'FaceAlpha',0.3,'EdgeColor','none');
patch([xb(5:7) fliplr(xb(5:7))],[squeeze(no2_sum(5:7,2,2))' fliplr(squeeze(no2_sum(5:7,2,3))')],cmap(2,:),'FaceAlpha',0.3,'EdgeColor','none');
arrow([x_pert(1)*ones(3,1)+jit no2_pert(1,:,2)'],[x_pert(1)*ones(3,1)+jit no2_pert(2,:,2)'],'Width',0.1);
arrow([x_pert(2)*ones(3,1)+jit no2_pert(1,:,2)'],[x_pert(2)*ones(3,1)+jit no2_pert(3,:,2)'],'Width',0.1);
hold 'off'
box 'on'
myTxtFmt(title('Week 7-8','FontWeight','normal'),20,0);

%%NO3
% Data wrangling
no3_dat=NaN(9,2,20);
xf=[0:25:100 75 50 25 0];
xb=[100 75 50 25 0 25 50 75 100];
for i=1:5
	temp=dat.NO3(matches(dat.Pot,pots(21:40))+matches(dat.Direction,"F")+(dat.CaNO3==xf(i))==3)';
	tl=length(temp);
	no3_dat(i,1,1:tl)=temp;
	temp=dat.NO3(matches(dat.Pot,pots(1:20))+matches(dat.Direction,"B")+(dat.CaNO3==xb(i))==3)';
	tl=length(temp);
	no3_dat(i,2,1:tl)=temp;
end
for i=6:9
	temp=dat.NO3(matches(dat.Pot,pots(21:40))+matches(dat.Direction,"B")+(dat.CaNO3==xf(i))==3)';
	tl=length(temp);
	no3_dat(i,1,1:tl)=temp;
	temp=dat.NO3(matches(dat.Pot,pots(1:20))+matches(dat.Direction,"F")+(dat.CaNO3==xb(i))==3)';
	tl=length(temp);
	no3_dat(i,2,1:tl)=temp;
end

no3_sum=NaN(9,2,3);
for i=1:9
	no3_sum(i,1,1)=mean(no3_dat(i,1,:),"omitnan");
	temp=squeeze(no3_dat(i,1,~isnan(squeeze(no3_dat(i,1,:)))));
	no3_sum(i,1,2:3)=bootci(999,@mean,temp); 
	no3_sum(i,2,1)=mean(no3_dat(i,2,:),"omitnan");
	temp=squeeze(no3_dat(i,2,~isnan(squeeze(no3_dat(i,2,:)))));
	no3_sum(i,2,2)=std(no3_dat(i,2,:),"omitnan");
	no3_sum(i,2,2:3)=bootci(999,@mean,temp);
end

% Pertubation

no3_pert=NaN(3,3,2); %First row - init, Second row - final for right pert, Third row- final for left pert; Columns y perts; Third index - 1 for week 4 and 2 for 
no3_pert(1,1,1)=0.25*no3_sum(3,1,1)+0.75*no3_sum(3,2,1);
no3_pert(1,2,1)=0.5*no3_sum(3,1,1)+0.5*no3_sum(3,2,1);
no3_pert(1,3,1)=0.75*no3_sum(3,1,1)+0.25*no3_sum(3,2,1);
no3_pert(1,1,2)=0.25*no3_sum(7,1,1)+0.75*no3_sum(7,2,1);
no3_pert(1,2,2)=0.5*no3_sum(7,1,1)+0.5*no3_sum(7,2,1);
no3_pert(1,3,2)=0.75*no3_sum(7,1,1)+0.25*no3_sum(7,2,1);

no3_pert(2,1,1)=mean(dat.NO3((dat.Week==4)+matches(dat.Y,"25F/75B")+(dat.CaNO3==x_pert(1))==3));
no3_pert(2,2,1)=mean(dat.NO3((dat.Week==4)+matches(dat.Y,"50F/50B")+(dat.CaNO3==x_pert(1))==3));
no3_pert(2,3,1)=mean(dat.NO3((dat.Week==4)+matches(dat.Y,"75F/25B")+(dat.CaNO3==x_pert(1))==3));
no3_pert(3,1,1)=mean(dat.NO3((dat.Week==4)+matches(dat.Y,"25F/75B")+(dat.CaNO3==x_pert(2))==3));
no3_pert(3,2,1)=mean(dat.NO3((dat.Week==4)+matches(dat.Y,"50F/50B")+(dat.CaNO3==x_pert(2))==3));
no3_pert(3,3,1)=mean(dat.NO3((dat.Week==4)+matches(dat.Y,"75F/25B")+(dat.CaNO3==x_pert(2))==3));

no3_pert(2,1,2)=mean(dat.NO3((dat.Week==8)+matches(dat.Y,"25F/75B")+(dat.CaNO3==x_pert(1))==3));
no3_pert(2,2,2)=mean(dat.NO3((dat.Week==8)+matches(dat.Y,"50F/50B")+(dat.CaNO3==x_pert(1))==3));
no3_pert(2,3,2)=mean(dat.NO3((dat.Week==8)+matches(dat.Y,"75F/25B")+(dat.CaNO3==x_pert(1))==3));
no3_pert(3,1,2)=mean(dat.NO3((dat.Week==8)+matches(dat.Y,"25F/75B")+(dat.CaNO3==x_pert(2))==3));
no3_pert(3,2,2)=mean(dat.NO3((dat.Week==8)+matches(dat.Y,"50F/50B")+(dat.CaNO3==x_pert(2))==3));
no3_pert(3,3,2)=mean(dat.NO3((dat.Week==8)+matches(dat.Y,"75F/25B")+(dat.CaNO3==x_pert(2))==3));

% Figures
subplot(3,2,3);
ax3=gca;
ax3.FontSize=15;
cmap=lines(4);
xlim([0 100]);
ylim([0 200]);
xticks(0:25:100);
arrow([xf(1:2)' squeeze(no3_sum(1:2,1,1))],[xf(2:3)' squeeze(no3_sum(2:3,1,1))],'Width',4);
arrow([xb(1:2)' squeeze(no3_sum(1:2,2,1))],[xb(2:3)' squeeze(no3_sum(2:3,2,1))],'Width',1);
hold 'on'
patch([xf(1:3) fliplr(xf(1:3))],[squeeze(no3_sum(1:3,1,2))' fliplr(squeeze(no3_sum(1:3,1,3))')],cmap(1,:),'FaceAlpha',0.3,'EdgeColor','none');
patch([xb(1:3) fliplr(xb(1:3))],[squeeze(no3_sum(1:3,2,2))' fliplr(squeeze(no3_sum(1:3,2,3))')],cmap(2,:),'FaceAlpha',0.3,'EdgeColor','none');
arrow([x_pert(1)*ones(3,1)+jit no3_pert(1,:,1)'],[x_pert(1)*ones(3,1)+jit no3_pert(2,:,1)'],'Width',0.1);
arrow([x_pert(2)*ones(3,1)+jit no3_pert(1,:,1)'],[x_pert(2)*ones(3,1)+jit no3_pert(3,:,1)'],'Width',0.1);
hold 'off'
box 'on'
myTxtFmt(ylabel('NO_3^- (mg/l)'),20,0);

subplot(3,2,4)
ax4=gca;
ax4.FontSize=15;%subplot('Position',[0.4 0.15 0.23 0.72])
xlim([0 100]);
ylim([0 200]);
xticks(0:25:100);
arrow([xf(5:6)' squeeze(no3_sum(5:6,1,1))],[xf(6:7)' squeeze(no3_sum(6:7,1,1))],'Width',1);
arrow([xb(5:6)' squeeze(no3_sum(5:6,2,1))],[xb(6:7)' squeeze(no3_sum(6:7,2,1))],'Width',4);
hold 'on'
patch([xf(5:7) fliplr(xf(5:7))],[squeeze(no3_sum(5:7,1,2))' fliplr(squeeze(no3_sum(5:7,1,3))')],cmap(1,:),'FaceAlpha',0.3,'EdgeColor','none');
patch([xb(5:7) fliplr(xb(5:7))],[squeeze(no3_sum(5:7,2,2))' fliplr(squeeze(no3_sum(5:7,2,3))')],cmap(2,:),'FaceAlpha',0.3,'EdgeColor','none');
arrow([x_pert(1)*ones(3,1)+jit no3_pert(1,:,2)'],[x_pert(1)*ones(3,1)+jit no3_pert(2,:,2)'],'Width',0.1);
arrow([x_pert(2)*ones(3,1)+jit no3_pert(1,:,2)'],[x_pert(2)*ones(3,1)+jit no3_pert(3,:,2)'],'Width',0.1);
hold 'off'
box 'on'

%%H2O
% Data wrangling
h2o_dat=NaN(9,2,20);
xf=[0:25:100 75 50 25 0];
xb=[100 75 50 25 0 25 50 75 100];
for i=1:5
	temp=dat.H2O(matches(dat.Pot,pots(21:40))+matches(dat.Direction,"F")+(dat.CaNO3==xf(i))==3)';
	tl=length(temp);
	h2o_dat(i,1,1:tl)=temp;
	temp=dat.H2O(matches(dat.Pot,pots(1:20))+matches(dat.Direction,"B")+(dat.CaNO3==xb(i))==3)';
	tl=length(temp);
	h2o_dat(i,2,1:tl)=temp;
end
for i=6:9
	temp=dat.H2O(matches(dat.Pot,pots(21:40))+matches(dat.Direction,"B")+(dat.CaNO3==xf(i))==3)';
	tl=length(temp);
	h2o_dat(i,1,1:tl)=temp;
	temp=dat.H2O(matches(dat.Pot,pots(1:20))+matches(dat.Direction,"F")+(dat.CaNO3==xb(i))==3)';
	tl=length(temp);
	h2o_dat(i,2,1:tl)=temp;
end

h2o_sum=NaN(9,2,3);
for i=1:9
	h2o_sum(i,1,1)=mean(h2o_dat(i,1,:),"omitnan");
	temp=squeeze(h2o_dat(i,1,~isnan(squeeze(h2o_dat(i,1,:)))));
	h2o_sum(i,1,2:3)=bootci(999,@mean,temp); 
	h2o_sum(i,2,1)=mean(h2o_dat(i,2,:),"omitnan");
	temp=squeeze(h2o_dat(i,2,~isnan(squeeze(h2o_dat(i,2,:)))));
	h2o_sum(i,2,2)=std(h2o_dat(i,2,:),"omitnan");
	h2o_sum(i,2,2:3)=bootci(999,@mean,temp);
end

% Pertubation

h2o_pert=NaN(3,3,2); %First row - init, Second row - final for right pert, Third row- final for left pert; Columns y perts; Third index - 1 for week 4 and 2 for 
h2o_pert(1,1,1)=0.25*h2o_sum(3,1,1)+0.75*h2o_sum(3,2,1);
h2o_pert(1,2,1)=0.5*h2o_sum(3,1,1)+0.5*h2o_sum(3,2,1);
h2o_pert(1,3,1)=0.75*h2o_sum(3,1,1)+0.25*h2o_sum(3,2,1);
h2o_pert(1,1,2)=0.25*h2o_sum(7,1,1)+0.75*h2o_sum(7,2,1);
h2o_pert(1,2,2)=0.5*h2o_sum(7,1,1)+0.5*h2o_sum(7,2,1);
h2o_pert(1,3,2)=0.75*h2o_sum(7,1,1)+0.25*h2o_sum(7,2,1);

h2o_pert(2,1,1)=mean(dat.H2O((dat.Week==4)+matches(dat.Y,"25F/75B")+(dat.CaNO3==x_pert(1))==3));
h2o_pert(2,2,1)=mean(dat.H2O((dat.Week==4)+matches(dat.Y,"50F/50B")+(dat.CaNO3==x_pert(1))==3));
h2o_pert(2,3,1)=mean(dat.H2O((dat.Week==4)+matches(dat.Y,"75F/25B")+(dat.CaNO3==x_pert(1))==3));
h2o_pert(3,1,1)=mean(dat.H2O((dat.Week==4)+matches(dat.Y,"25F/75B")+(dat.CaNO3==x_pert(2))==3));
h2o_pert(3,2,1)=mean(dat.H2O((dat.Week==4)+matches(dat.Y,"50F/50B")+(dat.CaNO3==x_pert(2))==3));
h2o_pert(3,3,1)=mean(dat.H2O((dat.Week==4)+matches(dat.Y,"75F/25B")+(dat.CaNO3==x_pert(2))==3));

h2o_pert(2,1,2)=mean(dat.H2O((dat.Week==8)+matches(dat.Y,"25F/75B")+(dat.CaNO3==x_pert(1))==3));
h2o_pert(2,2,2)=mean(dat.H2O((dat.Week==8)+matches(dat.Y,"50F/50B")+(dat.CaNO3==x_pert(1))==3));
h2o_pert(2,3,2)=mean(dat.H2O((dat.Week==8)+matches(dat.Y,"75F/25B")+(dat.CaNO3==x_pert(1))==3));
h2o_pert(3,1,2)=mean(dat.H2O((dat.Week==8)+matches(dat.Y,"25F/75B")+(dat.CaNO3==x_pert(2))==3));
h2o_pert(3,2,2)=mean(dat.H2O((dat.Week==8)+matches(dat.Y,"50F/50B")+(dat.CaNO3==x_pert(2))==3));
h2o_pert(3,3,2)=mean(dat.H2O((dat.Week==8)+matches(dat.Y,"75F/25B")+(dat.CaNO3==x_pert(2))==3));

% Figures
subplot(3,2,5);
ax5=gca;
ax5.FontSize=15;
cmap=lines(4);
xlim([0 100]);
ylim([0 520]);
xticks(0:25:100);
arrow([xf(1:2)' squeeze(h2o_sum(1:2,1,1))],[xf(2:3)' squeeze(h2o_sum(2:3,1,1))],'Width',4);
arrow([xb(1:2)' squeeze(h2o_sum(1:2,2,1))],[xb(2:3)' squeeze(h2o_sum(2:3,2,1))],'Width',1);
hold 'on'
patch([xf(1:3) fliplr(xf(1:3))],[squeeze(h2o_sum(1:3,1,2))' fliplr(squeeze(h2o_sum(1:3,1,3))')],cmap(1,:),'FaceAlpha',0.3,'EdgeColor','none');
patch([xb(1:3) fliplr(xb(1:3))],[squeeze(h2o_sum(1:3,2,2))' fliplr(squeeze(h2o_sum(1:3,2,3))')],cmap(2,:),'FaceAlpha',0.3,'EdgeColor','none');
arrow([x_pert(1)*ones(3,1)+jit h2o_pert(1,:,1)'],[x_pert(1)*ones(3,1)+jit h2o_pert(2,:,1)'],'Width',0.1);
arrow([x_pert(2)*ones(3,1)+jit h2o_pert(1,:,1)'],[x_pert(2)*ones(3,1)+jit h2o_pert(3,:,1)'],'Width',0.1);
hold 'off'
box 'on'
myTxtFmt(xlabel('% inorganic fertilizer'),20,0);
myTxtFmt(ylabel('H_2O (ml)'),20,0);

subplot(3,2,6)
ax6=gca;
ax6.FontSize=15;%subplot('Position',[0.4 0.15 0.23 0.72])
xlim([0 100]);
ylim([0 520]);
xticks(0:25:100);
arrow([xf(5:6)' squeeze(h2o_sum(5:6,1,1))],[xf(6:7)' squeeze(h2o_sum(6:7,1,1))],'Width',1);
arrow([xb(5:6)' squeeze(h2o_sum(5:6,2,1))],[xb(6:7)' squeeze(h2o_sum(6:7,2,1))],'Width',4);
hold 'on'
patch([xf(5:7) fliplr(xf(5:7))],[squeeze(h2o_sum(5:7,1,2))' fliplr(squeeze(h2o_sum(5:7,1,3))')],cmap(1,:),'FaceAlpha',0.3,'EdgeColor','none');
patch([xb(5:7) fliplr(xb(5:7))],[squeeze(h2o_sum(5:7,2,2))' fliplr(squeeze(h2o_sum(5:7,2,3))')],cmap(2,:),'FaceAlpha',0.3,'EdgeColor','none');
arrow([x_pert(1)*ones(3,1)+jit h2o_pert(1,:,2)'],[x_pert(1)*ones(3,1)+jit h2o_pert(2,:,2)'],'Width',0.1);
arrow([x_pert(2)*ones(3,1)+jit h2o_pert(1,:,2)'],[x_pert(2)*ones(3,1)+jit h2o_pert(3,:,2)'],'Width',0.1);
hold 'off'
box 'on'
myTxtFmt(xlabel('% inorganic fertilizer'),20,0);

printPdf(fig1,'figA3');
