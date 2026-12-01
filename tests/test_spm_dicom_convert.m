classdef test_spm_dicom_convert < matlab.unittest.TestCase
% Unit Tests for spm_dicom_convert (Siemens spectroscopy data)
%   spm_tests('class','unit','test','test_spm_dicom_convert')
%__________________________________________________________________________

% Copyright (C) 2026 Wellcome Centre for Human Neuroimaging

properties
   indir  % temporary folder for raw data
   outdir % temporary folder for converted data
end

methods (TestMethodSetup)
   function setup(testCase)
      import matlab.unittest.fixtures.TemporaryFolderFixture
      tmp = testCase.applyFixture(TemporaryFolderFixture);
      testCase.indir = tmp.Folder;
      tmp = testCase.applyFixture(TemporaryFolderFixture);
      testCase.outdir = tmp.Folder;
   end
end % TestMethodSetup


methods (Test)
function test_file_order(testCase)
% The result does not depend on file order or on the first InstanceNumber
for first = [0 1]
   for order = {1:4, 4:-1:1, [2 1 3 4], [2 3 1 4]}
      H = testCase.series(1, first);
      N = testCase.convert(H(order{1}), 1);
      testCase.verifyEqual(size(N.dat), [2 3 4 5 2]);
      testCase.verifyEqual(N.dat(:,:,:,:,:), testCase.expected(1));
      % In-plane half a voxel from the corner, through-plane slice centre
      testCase.verifyEqual(N.mat*[1 1 1 1]', [-(10+4) -(20+3) 30 1]', 'AbsTol',1e-4);
      testCase.verifyEqual(N.mat(1:3,1:3), diag([-8 -6 5]), 'AbsTol',1e-4);
   end
end
end

function test_several_series(testCase)
% Interleaved files of two series
H = [testCase.series(1, 0); testCase.series(2, 0)];
N = testCase.convert(H(:)', 2);
testCase.verifyEqual(N(1).dat(:,:,:,:,:), testCase.expected(1));
testCase.verifyEqual(N(2).dat(:,:,:,:,:), testCase.expected(2));
end

function test_incomplete_series(testCase)
% Series that are not complete are skipped, others are converted
bad = {testCase.series(1, 0), testCase.series(1, 0), testCase.series(1, 0)};
bad{1}(2) = [];                  % missing
bad{2}{2}.InstanceNumber = 0;    % duplicate
bad{3} = bad{3}(1);              % one file
for i=1:numel(bad)
   H   = [bad{i} testCase.series(2, 0)];
   out = testCase.verifyWarning(@() spm_dicom_convert(H,...
      'all','flat','nii',testCase.outdir), 'spm_dicom_convert:spectroscopy');
   testCase.assertNumElements(out.files, 1);
   N = nifti(out.files{1});
   testCase.verifyEqual(N.dat(:,:,:,:,:), testCase.expected(2));
   testCase.verifyNumElements(dir(fullfile(testCase.outdir,'*.nii')), 1);
end
% No output folder for a skipped series
out = fullfile(testCase.outdir, 'skipped');
mkdir(out);
testCase.verifyWarning(@() spm_dicom_convert(bad{1},...
   'all','series','nii',out), 'spm_dicom_convert:spectroscopy');
testCase.verifyNumElements(dir(out), 2); % . and ..
end

function test_no_series_uid(testCase)
% The SeriesInstanceUID can be missing, for example in anonymised data
H = cellfun(@(h) rmfield(h,'SeriesInstanceUID'), testCase.series(1, 0), 'UniformOutput',false);
N = testCase.convert(H, 1);
testCase.verifyEqual(N.dat(:,:,:,:,:), testCase.expected(1));
end

function test_position(testCase)
% The grid centre is [18 29 37.5], with voxels of 8 x 6 x 5 mm
c = [18 29 37.5];
testCase.verifyEqual(testCase.shift(c, 1, false), [0 0 0], 'AbsTol',1e-4);
% Missing slab offset
testCase.verifyEqual(testCase.shift(c+[0 0 20], 1, true), [0 0 20], 'AbsTol',1e-4);
testCase.verifyEqual(testCase.shift(c+[7 -9 20], 1, true), [7 -9 20], 'AbsTol',1e-4);
% Half a voxel in plane or through plane
testCase.verifyEqual(testCase.shift(c+[4 3 0], 1, true), [0 0 0], 'AbsTol',1e-4);
testCase.verifyEqual(testCase.shift(c-[0 0 2.5], 1, true), [0 0 0], 'AbsTol',1e-4);
% Several slabs
testCase.verifyEqual(testCase.shift(c+[0 0 20], 2, false), [0 0 0], 'AbsTol',1e-4);
end

function test_no_pixel_data(testCase)
% Other files without pixel data do not stop the conversion
other = struct('Filename','raw', 'Modality','MR', ...
   'SOPClassUID','1.2.840.10008.5.1.4.1.1.66');
N = testCase.convert([{other} testCase.series(1, 0)], 1);
testCase.verifyEqual(N.dat(:,:,:,:,:), testCase.expected(1));
end
end % methods (Test)


methods
function d = shift(testCase, pos, nslab, warns)
% Shift of the grid (patient coordinates) for a protocol slab centre
H = testCase.series(1, 0);
for i=1:numel(H)
   H{i}.CSAMiscProtocolHeaderInfoVB.item.val = sprintf(['### ASCCONV BEGIN ###\n' ...
      'sSpecPara.lVectorSize\t = \t5\nsSliceArray.lSize\t = \t%d\n' ...
      'sSliceArray.asSlice[0].sPosition.dSag\t = \t%g\n' ...
      'sSliceArray.asSlice[0].sPosition.dCor\t = \t%g\n' ...
      'sSliceArray.asSlice[0].sPosition.dTra\t = \t%g\n' ...
      'sSliceArray.asSlice[0].sNormal.dTra\t = \t1\n### ASCCONV END ###'], nslab, pos);
end
fun = @() spm_dicom_convert(H, 'all','flat','nii',testCase.outdir);
if warns
   out = testCase.verifyWarning(fun, 'spm_dicom_convert:spectroscopy');
else
   out = testCase.verifyWarningFree(fun);
end
N = nifti(out.files{1});
d = (N.mat(1:3,4)' - [-(10-4) -(20-3) 25]).*[-1 -1 1];
end

function N = convert(testCase, H, n)
out = spm_dicom_convert(H, 'all','flat','nii',testCase.outdir);
testCase.assertNumElements(out.files, n);
N = nifti(char(out.files));
end

function H = series(testCase, num, first)
% Four slices with 2x3 voxels and 5 timepoints
H = cell(1,4);
for i=1:4
   fname = fullfile(testCase.indir, sprintf('s%d_%d.raw',num,i));
   dat   = testCase.expected(num);
   dat   = permute(dat(:,:,i,:,:), [5 4 1 2 3]);
   fid   = fopen(fname,'w','ieee-le');
   fwrite(fid, dat, 'float32');
   fclose(fid);
   H{i}  = struct('Filename',fname, 'Modality','MR', ...
      'SOPClassUID','1.3.12.2.1107.5.9.1', ...
      'PrivateCreatorCode','SIEMENS CSA NON-IMAGE ', ...
      'PatientID','test', ...
      'SeriesInstanceUID',sprintf('1.2.%d',num), 'SeriesNumber',num, 'ProtocolName','test', ...
      'AcquisitionNumber',1, 'InstanceNumber',first+i-1, ...
      'StartOfCSAData',0, 'SizeOfCSAData',2*3*5*2*4);
   H{i}.CSANonImageHeaderInfoVB = struct('name',{},'nitems',{},'item',{});
   csa = {'Columns',2, 'Rows',3, 'NumberOfFrames',4, ...
      'ImageOrientationPatient',[1 0 0 0 1 0], ...
      'ImagePositionPatient',[10 20 30], 'PixelSpacing',[6 8], ...
      'SliceThickness',5, 'VoiThickness',80};
   item = struct('xx',[1 1 1 1], 'val',sprintf(['### ASCCONV BEGIN ###\n' ...
      'sSpecPara.lVectorSize\t = \t5\n### ASCCONV END ###']));
   H{i}.CSAMiscProtocolHeaderInfoVB = struct('name','MrPhoenixProtocol', ...
      'nitems',1, 'item',item);
   for j=1:2:numel(csa)
      H{i} = testCase.setcsa(H{i}, csa{j:j+1});
   end
end
end
end % methods

methods (Static)
function dat = expected(num)
dat = 1000*num + reshape(1:2*3*4*5*2, [2 3 4 5 2]);
end

function H = setcsa(H, name, val)
item = struct('xx',{},'val',{});
for i=1:numel(val)
   item(i).xx  = [1 1 1 1];
   item(i).val = sprintf('%.8f',val(i));
end
csa = H.CSANonImageHeaderInfoVB;
ind = find(strcmp({csa.name}, name));
if isempty(ind), ind = numel(csa)+1; end
csa(ind).name   = name;
csa(ind).nitems = numel(val);
csa(ind).item   = item;
H.CSANonImageHeaderInfoVB = csa;
end
end % methods (Static)

end
