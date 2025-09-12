clear all
close all hidden

model='interaction';

dat=readtable('fert_data','VariableNamingRule','preserve');

pots=unique(dat.Pot);	% Pot names

np=length(pots);	% Number of pots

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

fig1=figure('Position',[15 45 1000 400]);
subplot(1,2,1)
cmap=lines(4);
xlim([0 100]);
ylim([0 370]);
arrow([xf(1:end-1)' squeeze(h2o_sum(1:end-1,1,1))],[xf(2:end)' squeeze(h2o_sum(2:end,1,1))]);
hold 'on'
patch([xf(1:5) fliplr(xf(1:5))],[squeeze(h2o_sum(1:5,1,2))' fliplr(squeeze(h2o_sum(1:5,1,3))')],cmap(1,:),'FaceAlpha',0.3,'EdgeColor','none');
patch([xf(5:9) fliplr(xf(5:9))],[squeeze(h2o_sum(5:9,1,2))' fliplr(squeeze(h2o_sum(5:9,1,3))')],cmap(1,:),'FaceAlpha',0.3,'EdgeColor','none');
hold 'off'
xlabel('Fertization');
ylabel('H2O');
title('Starting forward');

subplot(1,2,2)
xlim([0 100]);
ylim([0 370]);
arrow([xb(1:end-1)' squeeze(h2o_sum(1:end-1,2,1))],[xb(2:end)' squeeze(h2o_sum(2:end,2,1))]);
hold 'on'
patch([xb(1:5) fliplr(xb(1:5))],[squeeze(h2o_sum(1:5,2,2))' fliplr(squeeze(h2o_sum(1:5,2,3))')],cmap(2,:),'FaceAlpha',0.3,'EdgeColor','none');
patch([xb(5:9) fliplr(xb(5:9))],[squeeze(h2o_sum(5:9,2,2))' fliplr(squeeze(h2o_sum(5:9,2,3))')],cmap(2,:),'FaceAlpha',0.3,'EdgeColor','none');
hold 'off'
xlabel('Fertization');
ylabel('H2O');
title('Starting backward');

printPdf(fig1,'dir_pots_h2o');

% Three-way ANOVA on all nonperturbed data
% Data wrangling (linear indexing) specifically for ANOVA
n_dat=sum(sum(sum(isnan(h2o_dat))))+sum(sum(isnan(squeeze(h2o_dat(5,:,:)))));
lin_dat=NaN(1,n_dat);
g1=NaN(1,n_dat);	% Fertilization
g2=NaN(1,n_dat);	% Current direction
g3=NaN(1,n_dat);	% Starting direction

xf=[0:25:100 75 50 25 0];
xb=[100 75 50 25 0:25:100];

j=1;
for i1=1:2
	nfb=j-1;
	for i2=1:9
		for i3=1:20
			if ~isnan(h2o_dat(i2,i1,i3))
				lin_dat(1,j)=h2o_dat(i2,i1,i3);
				if i1==1
					g1(1,j)=xf(i2);
				else
					g1(1,j)=xb(i2);
				end
				if i2<6
					g2(1,j)=i1-1;
				else
					g2(1,j)=~(i1-1);
				end
				g3(1,j)=i1-1;
				j=j+1;
				if i2==5
					lin_dat(1,j)=lin_dat(1,j-1);
					g1(1,j)=g1(1,j-1);
					g2(1,j)=~g2(1,j-1);
					g3(1,j)=g3(1,j-1);
					j=j+1;
				end
			end
		end
	end
end

% Regression
lmtbl=table(g1',g2',g3',lin_dat','VariableNames',{'Fert.','St. dir.','Cur. dir.','y'});
lmmdl=fitlm(lmtbl,'interactions')

% Three-way ANOVA
anovan(lin_dat,{g1,g2,g3},'model',model,'varnames',{'Fert.','St. dir.','Cur. dir.'});

% Two-way ANOVA starting forward
lin_dat_f=lin_dat(1,1:nfb);
g1_f=g1(1,1:nfb);
g2_f=g2(1,1:nfb);

anovan(lin_dat_f,{g1_f,g2_f},'model',model,'varnames',{'Fert.','Dir.'});

% Two-way ANOVA starting backward
lin_dat_b=lin_dat(1,nfb+1:end);
g1_b=g1(1,nfb+1:end);
g2_b=g2(1,nfb+1:end);

anovan(lin_dat_b,{g1_b,g2_b},'model',model,'varnames',{'Fert.','Dir.'});

% Two-way ANOVA comparing starting forward going forward and starting backward going forward
ff_ind=find(g2_f==0);
lin_dat_ff=lin_dat_f(ff_ind);
g1_ff=g1_f(ff_ind);
g2_ff=g2_f(ff_ind);

bf_ind=find(g2_b==0);
lin_dat_bf=lin_dat_b(bf_ind);
g1_bf=g1_b(bf_ind);
g2_bf=g2_b(bf_ind);

anovan([lin_dat_ff lin_dat_bf],{[g1_ff g1_bf],[g2_ff ~g2_bf]},'model',model,'varnames',{'Fert.','Dir.'});

% Two-way ANOVA comparing starting forward going forward and starting backward going backward
bb_ind=find(g2_b==1);
lin_dat_bb=lin_dat_b(bb_ind);
g1_bb=g1_b(bb_ind);
g2_bb=g2_b(bb_ind);

anovan([lin_dat_ff lin_dat_bb],{[g1_ff g1_bb],[g2_ff g2_bb]},'model',model,'varnames',{'Fert.','Dir.'});

% Two-way ANOVA comparing starting forward going backward and backward starting going forward
fb_ind=find(g2_f==1);
lin_dat_fb=lin_dat_f(fb_ind);
g1_fb=g1_f(fb_ind);
g2_fb=g2_f(fb_ind);

anovan([lin_dat_fb lin_dat_bf],{[g1_fb g1_bf],[g2_fb g2_bf]},'model',model,'varnames',{'Fert.','Dir.'});

% Two-way ANOVA comparing starting forward going backward and starting backward going backward
anovan([lin_dat_fb lin_dat_bb],{[g1_fb g1_bb],[g2_fb ~g2_bb]},'model',model,'varnames',{'Fert.','Dir.'});

aovObj = findall(0,'Type','uicontrol','Tag','Heading');
aovObj(7).String='ANOVA (all)';
aovObj(6).String='ANOVA (starting forward - ff vs fb)';
aovObj(5).String='ANOVA (starting backward - bf vs bb)';
aovObj(4).String='ANOVA (ff vs bf)';
aovObj(3).String='ANOVA (ff vs bb)';
aovObj(2).String='ANOVA (fb vs bf)';
aovObj(1).String='ANOVA (fb vs bb)';

% ANOVA just for 50% fertilization
[p50 t50 stats50]=anova1([squeeze(h2o_dat([3 7],1,:))' squeeze(h2o_dat([3 7],2,:))']);
mc50=multcompare(stats50);

% 0%
[p0 t0 stats0]=anova1([squeeze(h2o_dat([1 9],1,:))' squeeze(h2o_dat(5,2,:))]);
mc0=multcompare(stats0);

% 100%
[p100 t100 stats100]=anova1([squeeze(h2o_dat(5,1,:)) squeeze(h2o_dat([1 9],2,:))']);
mc100=multcompare(stats100);

% Summary figure
fig2=figure();
xlim([0 100]);
ylim([0 370]);
arrow([xf(1:end-1)' squeeze(h2o_sum(1:end-1,1,1))],[xf(2:end)' squeeze(h2o_sum(2:end,1,1))]);
hold 'on'
patch([xf(1:5) fliplr(xf(1:5))],[squeeze(h2o_sum(1:5,1,2))' fliplr(squeeze(h2o_sum(1:5,1,3))')],cmap(1,:),'FaceAlpha',0.3,'EdgeColor','none');
patch([xf(5:9) fliplr(xf(5:9))],[squeeze(h2o_sum(5:9,1,2))' fliplr(squeeze(h2o_sum(5:9,1,3))')],cmap(2,:),'FaceAlpha',0.3,'EdgeColor','none');

arrow([xb(1:end-1)' squeeze(h2o_sum(1:end-1,2,1))],[xb(2:end)' squeeze(h2o_sum(2:end,2,1))]);
patch([xb(1:5) fliplr(xb(1:5))],[squeeze(h2o_sum(1:5,2,2))' fliplr(squeeze(h2o_sum(1:5,2,3))')],cmap(3,:),'FaceAlpha',0.3,'EdgeColor','none');
patch([xb(5:9) fliplr(xb(5:9))],[squeeze(h2o_sum(5:9,2,2))' fliplr(squeeze(h2o_sum(5:9,2,3))')],cmap(4,:),'FaceAlpha',0.3,'EdgeColor','none');
hold 'off'

xlabel('Fertization');
ylabel('H2O');
title('Summary');

printPdf(fig2,'hys_sum_h2o');

%Inferred bifurcation
h2o_full_sum=NaN(5,2,2);
for i=1:5
	h2o_full_sum(i,1,1)=mean([squeeze(h2o_dat(i,1,:)); squeeze(h2o_dat(6-i,2,:))],"omitnan");
	h2o_full_sum(i,1,2)=std([squeeze(h2o_dat(i,1,:)); squeeze(h2o_dat(6-i,2,:))],"omitnan");
end
for i=5:9
	h2o_full_sum(i-4,2,1)=mean([squeeze(h2o_dat(i,1,:)); squeeze(h2o_dat(14-i,2,:))],"omitnan");
	h2o_full_sum(i-4,2,2)=std([squeeze(h2o_dat(i,1,:)); squeeze(h2o_dat(14-i,2,:))],"omitnan");
end
