function tests = testLeida
tests = functiontests(localfunctions);
end

function setupOnce(tc)
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
if ispc
    interpreter = fullfile(root, '.venv', 'Scripts', 'python.exe');
else
    interpreter = fullfile(root, '.venv', 'bin', 'python');
end
pyenv('Version', interpreter, 'ExecutionMode', 'OutOfProcess');
insert(py.sys.path, int32(0), root);
tc.TestData.model = py.importlib.import_module('common.leida');
% CI 单独检出 Cabral 的固定版本，只读取原脚本，不执行数据加载和绘图。
tc.TestData.lines = splitlines(fileread(fullfile(root,'validation_output','cabral','LEiDA','LEiDA.m')));
end

function testVectors(tc)
rng(312);
for n = [7 100 400]
    phase = randn(n,12);
    % 正负各半且正负幅度不等，验证定号的第二条分支。
    if mod(n,2)==0
        phase(:,1) = [zeros(n/2,1); pi+0.35*alternating(n/2)];
    end
    expected = originalVectors(phase,tc.TestData.lines);
    actual = tc.TestData.model.leading_eigenvectors(py.numpy.array(py.json.loads(jsonencode(phase))));
    verifyEqual(tc,jsondecode(char(py.json.dumps(actual.tolist()))),expected,'AbsTol',1e-10);
end
end

function a = alternating(n)
a = (-1).^(1:n)';
end

function result = originalVectors(Phase_BOLD,lines)
% juanitacabral/LEiDA/LEiDA.m 第 82–109 行。补齐外层循环的变量。
[N_areas,Tmax] = size(Phase_BOLD);
Leading_Eig = zeros(Tmax,N_areas);
t_all=0;
s=1;
task=1;
Time_all=zeros(2,Tmax);
eval(strjoin(lines(82:109),newline));
result=Leading_Eig;
end

function testStates(tc)
for labels = {[0 1 1 0 0 2 0], [1 1 0 2 2 0 1 2], [0 0 0], [2 2 1 1]}
    expected = originalSummary(labels{1}(:)+1,4,2.1,tc.TestData.lines);
    input = py.numpy.array(py.json.loads(jsonencode(labels{1})));
    actual = tc.TestData.model.state_summary(input,int32(4),2.1);
    verifyEqual(tc,jsondecode(char(py.json.dumps(actual.tolist()))),expected,'AbsTol',1e-12);
end
end

function result = originalSummary(Ctime,rangeK,TR,lines)
% 上游第 156–182 行。给定同一状态序列，避开随机聚类初始化差异。
s=1;
task=1;
k=1;
eval(strjoin(lines(156:182),newline));
result=[P(:) LT(:)];
end
