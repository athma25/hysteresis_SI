clear all
close all hidden

dat=readtable('fert_data','VariableNamingRule','preserve');

pots=unique(dat.Pot);	% Pot names

np=length(pots);	% Number of pots

%%Germination
% Data wrangling
germ_dat=NaN(9,2,20); %Germ values going forward and backward 
xf=[0:25:100 75 50 25 0];
xb=[100 75 50 25 0 25 50 75 100];
for i=1:5
	temp=dat.Germ(matches(dat.Pot,pots(21:40))+matches(dat.Direction,"F")+(dat.CaNO3==xf(i))==3)';
	tl=length(temp);
	germ_dat(i,1,1:tl)=temp;
	temp=dat.Germ(matches(dat.Pot,pots(1:20))+matches(dat.Direction,"B")+(dat.CaNO3==xb(i))==3)';
	tl=length(temp);
	germ_dat(i,2,1:tl)=temp;
end
for i=6:9
	temp=dat.Germ(matches(dat.Pot,pots(21:40))+matches(dat.Direction,"B")+(dat.CaNO3==xf(i))==3)';
	tl=length(temp);
	germ_dat(i,1,1:tl)=temp;
	temp=dat.Germ(matches(dat.Pot,pots(1:20))+matches(dat.Direction,"F")+(dat.CaNO3==xb(i))==3)';
	tl=length(temp);
	germ_dat(i,2,1:tl)=temp;
end

germ_sum=NaN(9,2,3);
for i=1:9
	germ_sum(i,1,1)=mean(germ_dat(i,1,:),"omitnan");
	temp=squeeze(germ_dat(i,1,~isnan(squeeze(germ_dat(i,1,:)))));
	germ_sum(i,1,2:3)=bootci(999,@mean,temp); 
	germ_sum(i,2,1)=mean(germ_dat(i,2,:),"omitnan");
	temp=squeeze(germ_dat(i,2,~isnan(squeeze(germ_dat(i,2,:)))));
	germ_sum(i,2,2:3)=bootci(999,@mean,temp);
end

% Pertubation
x_pert=[56.25 43.75];
jit=[-2; 0; 2];

germ_pert=NaN(3,3,2); %First row - init, Second row - final for right pert, Third row- final for left pert; Columns y perts; Third index - 1 for week 4 and 2 for 
germ_pert(1,1,1)=0.25*germ_sum(3,1,1)+0.75*germ_sum(3,2,1);
germ_pert(1,2,1)=0.5*germ_sum(3,1,1)+0.5*germ_sum(3,2,1);
germ_pert(1,3,1)=0.75*germ_sum(3,1,1)+0.25*germ_sum(3,2,1);
germ_pert(1,1,2)=0.25*germ_sum(7,1,1)+0.75*germ_sum(7,2,1);
germ_pert(1,2,2)=0.5*germ_sum(7,1,1)+0.5*germ_sum(7,2,1);
germ_pert(1,3,2)=0.75*germ_sum(7,1,1)+0.25*germ_sum(7,2,1);

germ_pert(2,1,1)=mean(dat.Germ((dat.Week==4)+matches(dat.Y,"25F/75B")+(dat.CaNO3==x_pert(1))==3));
germ_pert(2,2,1)=mean(dat.Germ((dat.Week==4)+matches(dat.Y,"50F/50B")+(dat.CaNO3==x_pert(1))==3));
germ_pert(2,3,1)=mean(dat.Germ((dat.Week==4)+matches(dat.Y,"75F/25B")+(dat.CaNO3==x_pert(1))==3));
germ_pert(3,1,1)=mean(dat.Germ((dat.Week==4)+matches(dat.Y,"25F/75B")+(dat.CaNO3==x_pert(2))==3));
germ_pert(3,2,1)=mean(dat.Germ((dat.Week==4)+matches(dat.Y,"50F/50B")+(dat.CaNO3==x_pert(2))==3));
germ_pert(3,3,1)=mean(dat.Germ((dat.Week==4)+matches(dat.Y,"75F/25B")+(dat.CaNO3==x_pert(2))==3));

germ_pert(2,1,2)=mean(dat.Germ((dat.Week==8)+matches(dat.Y,"25F/75B")+(dat.CaNO3==x_pert(1))==3));
germ_pert(2,2,2)=mean(dat.Germ((dat.Week==8)+matches(dat.Y,"50F/50B")+(dat.CaNO3==x_pert(1))==3));
germ_pert(2,3,2)=mean(dat.Germ((dat.Week==8)+matches(dat.Y,"75F/25B")+(dat.CaNO3==x_pert(1))==3));
germ_pert(3,1,2)=mean(dat.Germ((dat.Week==8)+matches(dat.Y,"25F/75B")+(dat.CaNO3==x_pert(2))==3));
germ_pert(3,2,2)=mean(dat.Germ((dat.Week==8)+matches(dat.Y,"50F/50B")+(dat.CaNO3==x_pert(2))==3));
germ_pert(3,3,2)=mean(dat.Germ((dat.Week==8)+matches(dat.Y,"75F/25B")+(dat.CaNO3==x_pert(2))==3));

% Figures
fig1=figure('Position',[100 100 750 900]);
subplot(3,2,1);
ax1=gca;
ax1.FontSize=15;
cmap=lines(4);
xlim([0 100]);
ylim([0 40]);
xticks(0:25:100);
arrow([xf(1:2)' squeeze(germ_sum(1:2,1,1))],[xf(2:3)' squeeze(germ_sum(2:3,1,1))],'Width',4);
arrow([xb(1:2)' squeeze(germ_sum(1:2,2,1))],[xb(2:3)' squeeze(germ_sum(2:3,2,1))],'Width',1);
hold 'on'
patch([xf(1:3) fliplr(xf(1:3))],[squeeze(germ_sum(1:3,1,2))' fliplr(squeeze(germ_sum(1:3,1,3))')],cmap(1,:),'FaceAlpha',0.3,'EdgeColor','none');
patch([xb(1:3) fliplr(xb(1:3))],[squeeze(germ_sum(1:3,2,2))' fliplr(squeeze(germ_sum(1:3,2,3))')],cmap(2,:),'FaceAlpha',0.3,'EdgeColor','none');
arrow([x_pert(1)*ones(3,1)+jit germ_pert(1,:,1)'],[x_pert(1)*ones(3,1)+jit germ_pert(2,:,1)'],'Width',0.1);
arrow([x_pert(2)*ones(3,1)+jit germ_pert(1,:,1)'],[x_pert(2)*ones(3,1)+jit germ_pert(3,:,1)'],'Width',0.1);
hold 'off'
box 'on'
myTxtFmt(ylabel('#Germinations'),20,0);
myTxtFmt(title('Week 3-4','FontWeight','normal'),20,0);

subplot(3,2,2)
ax2=gca;
ax2.FontSize=15;%subplot('Position',[0.4 0.15 0.23 0.72])
xlim([0 100]);
ylim([0 40]);
xticks(0:25:100);
arrow([xf(5:6)' squeeze(germ_sum(5:6,1,1))],[xf(6:7)' squeeze(germ_sum(6:7,1,1))],'Width',1);
arrow([xb(5:6)' squeeze(germ_sum(5:6,2,1))],[xb(6:7)' squeeze(germ_sum(6:7,2,1))],'Width',4);
hold 'on'
patch([xf(5:7) fliplr(xf(5:7))],[squeeze(germ_sum(5:7,1,2))' fliplr(squeeze(germ_sum(5:7,1,3))')],cmap(1,:),'FaceAlpha',0.3,'EdgeColor','none');
patch([xb(5:7) fliplr(xb(5:7))],[squeeze(germ_sum(5:7,2,2))' fliplr(squeeze(germ_sum(5:7,2,3))')],cmap(2,:),'FaceAlpha',0.3,'EdgeColor','none');
arrow([x_pert(1)*ones(3,1)+jit germ_pert(1,:,2)'],[x_pert(1)*ones(3,1)+jit germ_pert(2,:,2)'],'Width',0.1);
arrow([x_pert(2)*ones(3,1)+jit germ_pert(1,:,2)'],[x_pert(2)*ones(3,1)+jit germ_pert(3,:,2)'],'Width',0.1);
hold 'off'
box 'on'
myTxtFmt(title('Week 7-8','FontWeight','normal'),20,0);

%%Diseased
% Data wrangling
dis_dat=NaN(9,2,20);
xf=[0:25:100 75 50 25 0];
xb=[100 75 50 25 0 25 50 75 100];
for i=1:5
	temp=dat.Disease(matches(dat.Pot,pots(21:40))+matches(dat.Direction,"F")+(dat.CaNO3==xf(i))==3)';
	tl=length(temp);
	dis_dat(i,1,1:tl)=temp;
	temp=dat.Disease(matches(dat.Pot,pots(1:20))+matches(dat.Direction,"B")+(dat.CaNO3==xb(i))==3)';
	tl=length(temp);
	dis_dat(i,2,1:tl)=temp;
end
for i=6:9
	temp=dat.Disease(matches(dat.Pot,pots(21:40))+matches(dat.Direction,"B")+(dat.CaNO3==xf(i))==3)';
	tl=length(temp);
	dis_dat(i,1,1:tl)=temp;
	temp=dat.Disease(matches(dat.Pot,pots(1:20))+matches(dat.Direction,"F")+(dat.CaNO3==xb(i))==3)';
	tl=length(temp);
	dis_dat(i,2,1:tl)=temp;
end

dis_sum=NaN(9,2,3);
for i=1:9
	dis_sum(i,1,1)=mean(dis_dat(i,1,:),"omitnan");
	temp=squeeze(dis_dat(i,1,~isnan(squeeze(dis_dat(i,1,:)))));
	dis_sum(i,1,2:3)=bootci(999,@mean,temp); 
	dis_sum(i,2,1)=mean(dis_dat(i,2,:),"omitnan");
	temp=squeeze(dis_dat(i,2,~isnan(squeeze(dis_dat(i,2,:)))));
	dis_sum(i,2,2)=std(dis_dat(i,2,:),"omitnan");
	dis_sum(i,2,2:3)=bootci(999,@mean,temp);
end

% Pertubation

dis_pert=NaN(3,3,2); %First row - init, Second row - final for right pert, Third row- final for left pert; Columns y perts; Third index - 1 for week 4 and 2 for 
dis_pert(1,1,1)=0.25*dis_sum(3,1,1)+0.75*dis_sum(3,2,1);
dis_pert(1,2,1)=0.5*dis_sum(3,1,1)+0.5*dis_sum(3,2,1);
dis_pert(1,3,1)=0.75*dis_sum(3,1,1)+0.25*dis_sum(3,2,1);
dis_pert(1,1,2)=0.25*dis_sum(7,1,1)+0.75*dis_sum(7,2,1);
dis_pert(1,2,2)=0.5*dis_sum(7,1,1)+0.5*dis_sum(7,2,1);
dis_pert(1,3,2)=0.75*dis_sum(7,1,1)+0.25*dis_sum(7,2,1);

dis_pert(2,1,1)=mean(dat.Disease((dat.Week==4)+matches(dat.Y,"25F/75B")+(dat.CaNO3==x_pert(1))==3));
dis_pert(2,2,1)=mean(dat.Disease((dat.Week==4)+matches(dat.Y,"50F/50B")+(dat.CaNO3==x_pert(1))==3));
dis_pert(2,3,1)=mean(dat.Disease((dat.Week==4)+matches(dat.Y,"75F/25B")+(dat.CaNO3==x_pert(1))==3));
dis_pert(3,1,1)=mean(dat.Disease((dat.Week==4)+matches(dat.Y,"25F/75B")+(dat.CaNO3==x_pert(2))==3));
dis_pert(3,2,1)=mean(dat.Disease((dat.Week==4)+matches(dat.Y,"50F/50B")+(dat.CaNO3==x_pert(2))==3));
dis_pert(3,3,1)=mean(dat.Disease((dat.Week==4)+matches(dat.Y,"75F/25B")+(dat.CaNO3==x_pert(2))==3));

dis_pert(2,1,2)=mean(dat.Disease((dat.Week==8)+matches(dat.Y,"25F/75B")+(dat.CaNO3==x_pert(1))==3));
dis_pert(2,2,2)=mean(dat.Disease((dat.Week==8)+matches(dat.Y,"50F/50B")+(dat.CaNO3==x_pert(1))==3));
dis_pert(2,3,2)=mean(dat.Disease((dat.Week==8)+matches(dat.Y,"75F/25B")+(dat.CaNO3==x_pert(1))==3));
dis_pert(3,1,2)=mean(dat.Disease((dat.Week==8)+matches(dat.Y,"25F/75B")+(dat.CaNO3==x_pert(2))==3));
dis_pert(3,2,2)=mean(dat.Disease((dat.Week==8)+matches(dat.Y,"50F/50B")+(dat.CaNO3==x_pert(2))==3));
dis_pert(3,3,2)=mean(dat.Disease((dat.Week==8)+matches(dat.Y,"75F/25B")+(dat.CaNO3==x_pert(2))==3));

% Figures
subplot(3,2,3);
ax3=gca;
ax3.FontSize=15;
cmap=lines(4);
xlim([0 100]);
ylim([0 8]);
xticks(0:25:100);
arrow([xf(1:2)' squeeze(dis_sum(1:2,1,1))],[xf(2:3)' squeeze(dis_sum(2:3,1,1))],'Width',4);
arrow([xb(1:2)' squeeze(dis_sum(1:2,2,1))],[xb(2:3)' squeeze(dis_sum(2:3,2,1))],'Width',1);
hold 'on'
patch([xf(1:3) fliplr(xf(1:3))],[squeeze(dis_sum(1:3,1,2))' fliplr(squeeze(dis_sum(1:3,1,3))')],cmap(1,:),'FaceAlpha',0.3,'EdgeColor','none');
patch([xb(1:3) fliplr(xb(1:3))],[squeeze(dis_sum(1:3,2,2))' fliplr(squeeze(dis_sum(1:3,2,3))')],cmap(2,:),'FaceAlpha',0.3,'EdgeColor','none');
arrow([x_pert(1)*ones(3,1)+jit dis_pert(1,:,1)'],[x_pert(1)*ones(3,1)+jit dis_pert(2,:,1)'],'Width',0.1);
arrow([x_pert(2)*ones(3,1)+jit dis_pert(1,:,1)'],[x_pert(2)*ones(3,1)+jit dis_pert(3,:,1)'],'Width',0.1);
hold 'off'
box 'on'
myTxtFmt(ylabel('# Diseased seeds'),20,0);

subplot(3,2,4)
ax4=gca;
ax4.FontSize=15;%subplot('Position',[0.4 0.15 0.23 0.72])
xlim([0 100]);
ylim([0 8]);
xticks(0:25:100);
arrow([xf(5:6)' squeeze(dis_sum(5:6,1,1))],[xf(6:7)' squeeze(dis_sum(6:7,1,1))],'Width',1);
arrow([xb(5:6)' squeeze(dis_sum(5:6,2,1))],[xb(6:7)' squeeze(dis_sum(6:7,2,1))],'Width',4);
hold 'on'
patch([xf(5:7) fliplr(xf(5:7))],[squeeze(dis_sum(5:7,1,2))' fliplr(squeeze(dis_sum(5:7,1,3))')],cmap(1,:),'FaceAlpha',0.3,'EdgeColor','none');
patch([xb(5:7) fliplr(xb(5:7))],[squeeze(dis_sum(5:7,2,2))' fliplr(squeeze(dis_sum(5:7,2,3))')],cmap(2,:),'FaceAlpha',0.3,'EdgeColor','none');
arrow([x_pert(1)*ones(3,1)+jit dis_pert(1,:,2)'],[x_pert(1)*ones(3,1)+jit dis_pert(2,:,2)'],'Width',0.1);
arrow([x_pert(2)*ones(3,1)+jit dis_pert(1,:,2)'],[x_pert(2)*ones(3,1)+jit dis_pert(3,:,2)'],'Width',0.1);
hold 'off'
box 'on'

%%Weight
% Data wrangling
w_dat=NaN(9,2,20);
xf=[0:25:100 75 50 25 0];
xb=[100 75 50 25 0 25 50 75 100];
for i=1:5
	temp=dat.Weight(matches(dat.Pot,pots(21:40))+matches(dat.Direction,"F")+(dat.CaNO3==xf(i))==3)';
	tl=length(temp);
	w_dat(i,1,1:tl)=temp;
	temp=dat.Weight(matches(dat.Pot,pots(1:20))+matches(dat.Direction,"B")+(dat.CaNO3==xb(i))==3)';
	tl=length(temp);
	w_dat(i,2,1:tl)=temp;
end
for i=6:9
	temp=dat.Weight(matches(dat.Pot,pots(21:40))+matches(dat.Direction,"B")+(dat.CaNO3==xf(i))==3)';
	tl=length(temp);
	w_dat(i,1,1:tl)=temp;
	temp=dat.Weight(matches(dat.Pot,pots(1:20))+matches(dat.Direction,"F")+(dat.CaNO3==xb(i))==3)';
	tl=length(temp);
	w_dat(i,2,1:tl)=temp;
end

w_sum=NaN(9,2,3);
for i=1:9
	w_sum(i,1,1)=mean(w_dat(i,1,:),"omitnan");
	temp=squeeze(w_dat(i,1,~isnan(squeeze(w_dat(i,1,:)))));
	w_sum(i,1,2:3)=bootci(999,@mean,temp); 
	w_sum(i,2,1)=mean(w_dat(i,2,:),"omitnan");
	temp=squeeze(w_dat(i,2,~isnan(squeeze(w_dat(i,2,:)))));
	w_sum(i,2,2)=std(w_dat(i,2,:),"omitnan");
	w_sum(i,2,2:3)=bootci(999,@mean,temp);
end

% Pertubation

w_pert=NaN(3,3,2); %First row - init, Second row - final for right pert, Third row- final for left pert; Columns y perts; Third index - 1 for week 4 and 2 for 
w_pert(1,1,1)=0.25*w_sum(3,1,1)+0.75*w_sum(3,2,1);
w_pert(1,2,1)=0.5*w_sum(3,1,1)+0.5*w_sum(3,2,1);
w_pert(1,3,1)=0.75*w_sum(3,1,1)+0.25*w_sum(3,2,1);
w_pert(1,1,2)=0.25*w_sum(7,1,1)+0.75*w_sum(7,2,1);
w_pert(1,2,2)=0.5*w_sum(7,1,1)+0.5*w_sum(7,2,1);
w_pert(1,3,2)=0.75*w_sum(7,1,1)+0.25*w_sum(7,2,1);

w_pert(2,1,1)=mean(dat.Weight((dat.Week==4)+matches(dat.Y,"25F/75B")+(dat.CaNO3==x_pert(1))==3));
w_pert(2,2,1)=mean(dat.Weight((dat.Week==4)+matches(dat.Y,"50F/50B")+(dat.CaNO3==x_pert(1))==3));
w_pert(2,3,1)=mean(dat.Weight((dat.Week==4)+matches(dat.Y,"75F/25B")+(dat.CaNO3==x_pert(1))==3));
w_pert(3,1,1)=mean(dat.Weight((dat.Week==4)+matches(dat.Y,"25F/75B")+(dat.CaNO3==x_pert(2))==3));
w_pert(3,2,1)=mean(dat.Weight((dat.Week==4)+matches(dat.Y,"50F/50B")+(dat.CaNO3==x_pert(2))==3));
w_pert(3,3,1)=mean(dat.Weight((dat.Week==4)+matches(dat.Y,"75F/25B")+(dat.CaNO3==x_pert(2))==3));

w_pert(2,1,2)=mean(dat.Weight((dat.Week==8)+matches(dat.Y,"25F/75B")+(dat.CaNO3==x_pert(1))==3));
w_pert(2,2,2)=mean(dat.Weight((dat.Week==8)+matches(dat.Y,"50F/50B")+(dat.CaNO3==x_pert(1))==3));
w_pert(2,3,2)=mean(dat.Weight((dat.Week==8)+matches(dat.Y,"75F/25B")+(dat.CaNO3==x_pert(1))==3));
w_pert(3,1,2)=mean(dat.Weight((dat.Week==8)+matches(dat.Y,"25F/75B")+(dat.CaNO3==x_pert(2))==3));
w_pert(3,2,2)=mean(dat.Weight((dat.Week==8)+matches(dat.Y,"50F/50B")+(dat.CaNO3==x_pert(2))==3));
w_pert(3,3,2)=mean(dat.Weight((dat.Week==8)+matches(dat.Y,"75F/25B")+(dat.CaNO3==x_pert(2))==3));

% Figures
subplot(3,2,5);
ax5=gca;
ax5.FontSize=15;
cmap=lines(4);
xlim([0 100]);
ylim([1.5 4.2]);
xticks(0:25:100);
arrow([xf(1:2)' squeeze(w_sum(1:2,1,1))],[xf(2:3)' squeeze(w_sum(2:3,1,1))],'Width',4);
arrow([xb(1:2)' squeeze(w_sum(1:2,2,1))],[xb(2:3)' squeeze(w_sum(2:3,2,1))],'Width',1);
hold 'on'
patch([xf(1:3) fliplr(xf(1:3))],[squeeze(w_sum(1:3,1,2))' fliplr(squeeze(w_sum(1:3,1,3))')],cmap(1,:),'FaceAlpha',0.3,'EdgeColor','none');
patch([xb(1:3) fliplr(xb(1:3))],[squeeze(w_sum(1:3,2,2))' fliplr(squeeze(w_sum(1:3,2,3))')],cmap(2,:),'FaceAlpha',0.3,'EdgeColor','none');
arrow([x_pert(1)*ones(3,1)+jit w_pert(1,:,1)'],[x_pert(1)*ones(3,1)+jit w_pert(2,:,1)'],'Width',0.1);
arrow([x_pert(2)*ones(3,1)+jit w_pert(1,:,1)'],[x_pert(2)*ones(3,1)+jit w_pert(3,:,1)'],'Width',0.1);
hold 'off'
box 'on'
myTxtFmt(xlabel('% inorganic fertilizer'),20,0);
myTxtFmt(ylabel('Dry weight (g)'),20,0);

subplot(3,2,6)
ax6=gca;
ax6.FontSize=15;%subplot('Position',[0.4 0.15 0.23 0.72])
xlim([0 100]);
ylim([1.5 4.2]);
xticks(0:25:100);
arrow([xf(5:6)' squeeze(w_sum(5:6,1,1))],[xf(6:7)' squeeze(w_sum(6:7,1,1))],'Width',1);
arrow([xb(5:6)' squeeze(w_sum(5:6,2,1))],[xb(6:7)' squeeze(w_sum(6:7,2,1))],'Width',4);
hold 'on'
patch([xf(5:7) fliplr(xf(5:7))],[squeeze(w_sum(5:7,1,2))' fliplr(squeeze(w_sum(5:7,1,3))')],cmap(1,:),'FaceAlpha',0.3,'EdgeColor','none');
patch([xb(5:7) fliplr(xb(5:7))],[squeeze(w_sum(5:7,2,2))' fliplr(squeeze(w_sum(5:7,2,3))')],cmap(2,:),'FaceAlpha',0.3,'EdgeColor','none');
arrow([x_pert(1)*ones(3,1)+jit w_pert(1,:,2)'],[x_pert(1)*ones(3,1)+jit w_pert(2,:,2)'],'Width',0.1);
arrow([x_pert(2)*ones(3,1)+jit w_pert(1,:,2)'],[x_pert(2)*ones(3,1)+jit w_pert(3,:,2)'],'Width',0.1);
hold 'off'
box 'on'
myTxtFmt(xlabel('% inorganic fertilizer'),20,0);

printPdf(fig1,'figA4');
