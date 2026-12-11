### How to build
Place the needed files into `files`.
Run
```
docker build . -t rnaseq:devel
```

### Files needed for a Docker build
* `files/python27.tgz` - precompiled python 2.7 (it is EOL and there are no packages for it) with pip and `setuptools_scm` (see below).
* `files/squire-binaries.tgz` - precompiled binaries needed for SQuIRE (`stingtie` etc.).
* `files/squire.tgz` - source code for SQuIRE.
* `files/go.tgz` - Ontologizer and the data for GO
* `files/rnaseq.tgz` - source code for this repository. Can be created by `cd`'ing into the root directory of the repository and running `tar -czf rnaseq.tgz $(git ls-files) && mv rnaseq.tgz docker/files/`.
* The rest of the files are installed from the Debian repository usign `bookworm` as the base image.

### Building python2 from source
```
mkdir bookworm-python2
debootstrap bookworm bookworm-python2/ http://deb.debian.org/debian/
arch-chroot bookworm-python2/
cd
apt-get update
apt-get install build-essential wget zlib1g zlib1g-dev libssl3 libssl-dev
wget https://www.python.org/ftp/python/2.7.18/Python-2.7.18.tgz
tar -xf Python-2.7.18.tgz
cd Python-2.7.18
./configure --prefix=/opt/squire/ --with-ensurepip=install
make -j5
make install
/opt/squire/bin/pip install setuptools_scm
cd /
tar -cpzf python27.tgz /opt/squire/
```
Here we use `arch-chroot` script from `arch-install-scripts`, it is a wrapper which sets up the chroot and `chroot`'s into the directory Debian was bootstrapped in (see e.g. https://wiki.archlinux.org/title/Chroot#Using_chroot on how to do it without the `arch-chroot` wrapper - mount `/dev`, `proc`, `/sys`, set up `resolv.conf` etc.).

It can also be done in a (possibly virtual) machine running Debian 12.

###TODO
* Possibly use a newer R release via a binary package from https://docs.posit.co/resources/install-r/
