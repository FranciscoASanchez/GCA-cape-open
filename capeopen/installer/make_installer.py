"""Builds GCA-EoS-setup.exe: a self-extracting installer made with IExpress (part of Windows), which runs
install.cmd (copy to %LOCALAPPDATA%\\GCA-EoS and registration with COBIA).

Usage (from capeopen/, after make): python installer/make_installer.py bin out_dir
    bin: folder with GCAEoS_CAPEOPEN.dll, gcaeos.dll and data/ (FOR010.DAT ... FOR015.DAT, compounds.csv)
The files are staged in a folder of %TEMP% (IExpress and makecab do not like paths with blanks); the
version is the date and the commit of the last git commit (with "+" if the working tree has changes in what
goes into the package: SOURCES).
"""
import os, shutil, subprocess, sys, tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
PACKAGE = ['GCAEoS_CAPEOPEN.dll', 'gcaeos.dll']
DATA = ['FOR010.DAT', 'FOR011.DAT', 'FOR012.DAT', 'FOR013.DAT', 'FOR014.DAT', 'FOR015.DAT', 'compounds.csv']
SCRIPTS = ['install.cmd', 'uninstall.cmd', 'README.txt']
# paths (from the top of the repository) whose changes make the package differ from the commit
SOURCES = ['src', 'capi', 'capeopen', 'data', 'pure-properties/compounds.csv', 'config.mk']


def version():
    try:
        v = subprocess.run(['git', 'log', '-1', '--format=%cd-%h', '--date=format:%Y.%m.%d'], cwd=HERE,
                           capture_output=True, text=True, check=True).stdout.strip()
        dirty = subprocess.run(['git', 'status', '--porcelain', '--untracked-files=no', '--'] + SOURCES,
                               cwd=os.path.join(HERE, '..', '..'),
                               capture_output=True, text=True, check=True).stdout.strip()
        return v + ('+' if dirty else '')
    except (OSError, subprocess.CalledProcessError):
        return 'unknown'


def main():
    bindir, outdir = sys.argv[1:3]
    ver = version()
    stage = tempfile.mkdtemp(prefix='gcaeos_setup_')
    try:
        for f in PACKAGE:
            shutil.copy(os.path.join(bindir, f), stage)
        for f in DATA:
            shutil.copy(os.path.join(bindir, 'data', f), stage)
        for f in SCRIPTS:      # text with the version, CRLF line ends (cmd needs them)
            t = open(os.path.join(HERE, f), encoding='utf-8').read().replace('@VERSION@', ver)
            open(os.path.join(stage, f), 'w', encoding='latin-1', newline='\r\n').write(t)
        files = PACKAGE + DATA + SCRIPTS
        target = os.path.join(stage, 'GCA-EoS-setup.exe')
        sed = ['[Version]', 'Class=IEXPRESS', 'SEDVersion=3', '[Options]', 'PackagePurpose=InstallApp',
               'ShowInstallProgramWindow=0', 'HideExtractAnimation=1', 'UseLongFileName=1', 'InsideCompressed=0',
               'CAB_FixedSize=0', 'CAB_ResvCodeSigning=0', 'RebootMode=N', 'InstallPrompt=%InstallPrompt%',
               'DisplayLicense=%DisplayLicense%', 'FinishMessage=%FinishMessage%', 'TargetName=%TargetName%',
               'FriendlyName=%FriendlyName%', 'AppLaunched=%AppLaunched%', 'PostInstallCmd=%PostInstallCmd%',
               'AdminQuietInstCmd=%AdminQuietInstCmd%', 'UserQuietInstCmd=%UserQuietInstCmd%',
               'SourceFiles=SourceFiles', '[Strings]',
               'InstallPrompt=Install the GCA-EoS CAPE-OPEN property package (version %s) for the current user?' % ver,
               'DisplayLicense=', 'FinishMessage=', 'TargetName=' + target,
               'FriendlyName=GCA-EoS CAPE-OPEN property package', 'AppLaunched=cmd /c install.cmd',
               'PostInstallCmd=<None>', 'AdminQuietInstCmd=', 'UserQuietInstCmd=']
        sed += ['FILE%d="%s"' % (k, f) for k, f in enumerate(files)]
        sed += ['[SourceFiles]', 'SourceFiles0=' + stage + '\\', '[SourceFiles0]']
        sed += ['%%FILE%d%%=' % k for k in range(len(files))]
        sedfile = os.path.join(stage, 'setup.sed')
        open(sedfile, 'w', encoding='latin-1', newline='\r\n').write('\n'.join(sed) + '\n')
        iexpress = os.path.join(os.environ.get('SystemRoot', r'C:\Windows'), 'System32', 'iexpress.exe')
        subprocess.run([iexpress, '/N', '/Q', sedfile], check=True)
        if not os.path.exists(target):
            sys.exit('IExpress did not write %s' % target)
        os.makedirs(outdir, exist_ok=True)
        shutil.copy(target, outdir)
        print('%s (version %s, %d KB)' % (os.path.join(outdir, 'GCA-EoS-setup.exe'), ver,
                                         os.path.getsize(target) // 1024))
    finally:
        shutil.rmtree(stage, ignore_errors=True)


if __name__ == '__main__':
    main()
