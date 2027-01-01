#!/usr/bin/env bash
# Idempotent Ubuntu x86_64 EC2 bootstrap for Tier 1 #2 Paramecium Exp B (ParTIES).
# Security rule: never log or embed EC2 hostnames, IPs, .pem paths, AWS account IDs, or private S3 buckets.
set -euo pipefail

SCRATCH_DIR=""
INSTALL_DIR="${HOME}/tools/ParTIES"
PARTIES_REPO_URL="https://github.com/oarnaiz/ParTIES.git"
PARTIES_COMMIT="b742d45b9d3d779f3ea2b0f0fbf319c1345af68e"
MANIFEST_OUT=""
SKIP_APT="0"

usage() {
  cat <<'EOF'
Usage: setup_ec2_parties.sh [options]
  --scratch-dir DIR      Scratch root directory (default: auto-mount EC2 NVMe at /mnt/nvme if present, else /tmp/paramecium_exp_b)
  --install-dir DIR      Directory to clone ParTIES into (default: ~/tools/ParTIES)
  --parties-commit SHA   ParTIES git commit/tag to checkout (default: b742d45b9d3d779f3ea2b0f0fbf319c1345af68e)
  --manifest-out FILE    Output JSON tool-version manifest path (default: <scratch-dir>/tool_versions.json)
  --skip-apt             Skip apt-get package installation (use already installed tools)
  -h, --help             Show this help message
EOF
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    --scratch-dir)
      SCRATCH_DIR="$2"
      shift 2
      ;;
    --install-dir)
      INSTALL_DIR="$2"
      shift 2
      ;;
    --parties-commit)
      PARTIES_COMMIT="$2"
      shift 2
      ;;
    --manifest-out)
      MANIFEST_OUT="$2"
      shift 2
      ;;
    --skip-apt)
      SKIP_APT="1"
      shift
      ;;
    -h|--help)
      usage
      exit 0
      ;;
    *)
      echo "ERROR: Unknown argument: $1" >&2
      usage >&2
      exit 2
      ;;
  esac
done

SUDO=""
if [[ "${EUID:-$(id -u)}" -ne 0 ]]; then
  if command -v sudo >/dev/null 2>&1; then
    SUDO="sudo"
  fi
fi

NVME_MOUNTED="false"
NVME_MODEL_MATCHED="false"

detect_and_mount_ec2_nvme() {
  local target_mount="$1"
  if mountpoint -q "${target_mount}" 2>/dev/null; then
    NVME_MOUNTED="true"
    return 0
  fi

  local root_src=""
  local root_pk=""
  root_src="$(findmnt -n -o SOURCE / 2>/dev/null || true)"
  if [[ -n "${root_src}" ]]; then
    root_pk="$(lsblk -no PKNAME "${root_src}" 2>/dev/null | head -n 1 || true)"
  fi

  local candidate=""
  local dev_name=""
  local model_file=""
  local model_str=""
  for model_file in /sys/block/nvme*/device/model; do
    [[ -f "${model_file}" ]] || continue
    model_str="$(tr -d '\0\r\n' < "${model_file}" | sed 's/[[:space:]]*$//')"
    if [[ "${model_str}" == *"Amazon EC2 NVMe Instance Storage"* ]]; then
      dev_name="$(basename "$(dirname "$(dirname "${model_file}")")")"
      if [[ "${dev_name}" == "${root_pk}" ]]; then
        continue
      fi
      if [[ -b "/dev/${dev_name}" ]]; then
        candidate="/dev/${dev_name}"
        NVME_MODEL_MATCHED="true"
        break
      fi
    fi
  done

  if [[ -z "${candidate}" ]]; then
    return 1
  fi

  local existing_mnt=""
  existing_mnt="$(lsblk -no MOUNTPOINT "${candidate}" 2>/dev/null | awk 'NF{print; exit}' || true)"
  if [[ -n "${existing_mnt}" ]]; then
    if [[ "${existing_mnt}" == "${target_mount}" ]]; then
      NVME_MOUNTED="true"
      return 0
    fi
    # Reuse existing NVMe mount point via symlink or subdirectory safely
    mkdir -p "${existing_mnt}/exp_b_scratch"
    NVME_MOUNTED="true"
    SCRATCH_DIR="${existing_mnt}/exp_b_scratch"
    return 0
  fi

  local fs_type=""
  fs_type="$(${SUDO} blkid -o value -s TYPE "${candidate}" 2>/dev/null || true)"
  if [[ -z "${fs_type}" ]]; then
    ${SUDO} mkfs.ext4 -F -m 0 "${candidate}" >&2
  fi
  ${SUDO} mkdir -p "${target_mount}"
  ${SUDO} mount -o noatime,discard "${candidate}" "${target_mount}"
  ${SUDO} chown -R "$(id -u):$(id -g)" "${target_mount}"
  NVME_MOUNTED="true"
  return 0
}

if [[ -z "${SCRATCH_DIR}" ]]; then
  if detect_and_mount_ec2_nvme "/mnt/nvme"; then
    if [[ -z "${SCRATCH_DIR}" ]]; then
      SCRATCH_DIR="/mnt/nvme"
    fi
  else
    SCRATCH_DIR="/tmp/paramecium_exp_b"
  fi
else
  if [[ "${SCRATCH_DIR}" == "/mnt/nvme" || "${SCRATCH_DIR}" == /mnt/nvme/* ]]; then
    detect_and_mount_ec2_nvme "/mnt/nvme" || true
  fi
fi

mkdir -p "${SCRATCH_DIR}/work" "${SCRATCH_DIR}/refs"
if [[ -z "${MANIFEST_OUT}" ]]; then
  MANIFEST_OUT="${SCRATCH_DIR}/tool_versions.json"
fi
mkdir -p "$(dirname "${MANIFEST_OUT}")"

if [[ "${SKIP_APT}" != "1" ]]; then
  if command -v apt-get >/dev/null 2>&1; then
    export DEBIAN_FRONTEND=noninteractive
    ${SUDO} apt-get update -qq
    ${SUDO} apt-get install -y -qq \
      bowtie2 samtools bedtools perl python3 git curl ca-certificates \
      time gzip pigz build-essential cpanminus r-base-core \
      libfile-which-perl libparallel-forkmanager-perl liblist-moreutils-perl \
      libbio-perl-perl libbio-samtools-perl
    # Install optional/distro-dependent Perl modules required by PARTIES::Config
    ${SUDO} apt-get install -y -qq libbio-gff3-perl || true
    ${SUDO} apt-get install -y -qq libstatistics-r-perl || true
  fi
fi

# Verify and fallback-install required Perl modules for PARTIES::Config
for mod in File::Which Parallel::ForkManager List::MoreUtils Bio::SeqIO Bio::DB::Sam Bio::GFF3::LowLevel Statistics::R; do
  if ! perl -M"${mod}" -e 'exit 0' 2>/dev/null; then
    if command -v cpanm >/dev/null 2>&1; then
      ${SUDO} cpanm --notest --quiet "${mod}" >&2
    else
      echo "ERROR: Missing required Perl module ${mod} and cpanm is unavailable." >&2
      exit 1
    fi
  fi
done

mkdir -p "$(dirname "${INSTALL_DIR}")"
if [[ ! -d "${INSTALL_DIR}/.git" ]]; then
  git clone --quiet "${PARTIES_REPO_URL}" "${INSTALL_DIR}"
fi
git -C "${INSTALL_DIR}" fetch --quiet --tags origin
git -C "${INSTALL_DIR}" checkout --quiet "${PARTIES_COMMIT}"
PARTIES_ACTUAL_SHA="$(git -C "${INSTALL_DIR}" rev-parse HEAD)"
chmod +x "${INSTALL_DIR}/parties" "${INSTALL_DIR}/utils/gff2tab.pl"

export PATH="${INSTALL_DIR}:${PATH}"
export PERL5LIB="${INSTALL_DIR}/lib${PERL5LIB:+:${PERL5LIB}}"

# Verify ParTIES CLI responds cleanly (parties --help prints mode usage and exits non-zero; parties MIRET -help exits 0)
PARTIES_HELP_OUT="$(parties --help 2>&1 || true)"
if ! grep -q "MIRET" <<< "${PARTIES_HELP_OUT}" || ! grep -q "MILORD" <<< "${PARTIES_HELP_OUT}" || ! grep -q "Insert" <<< "${PARTIES_HELP_OUT}"; then
  echo "ERROR: ParTIES usage verification failed." >&2
  exit 1
fi
parties MIRET -help >/dev/null 2>&1
parties MILORD -help >/dev/null 2>&1
parties Insert -help >/dev/null 2>&1

for bin in bowtie2 bowtie2-build samtools bedtools perl python3 curl; do
  if ! command -v "${bin}" >/dev/null 2>&1; then
    echo "ERROR: Required binary not found on PATH: ${bin}" >&2
    exit 1
  fi
done

python3 - "${MANIFEST_OUT}" "${INSTALL_DIR}" "${PARTIES_REPO_URL}" "${PARTIES_ACTUAL_SHA}" "${SCRATCH_DIR}" "${NVME_MOUNTED}" "${NVME_MODEL_MATCHED}" <<'PY'
import datetime
import json
import platform
import subprocess
import sys
from pathlib import Path

manifest_out, install_dir, repo_url, commit_sha, scratch_dir, nvme_mounted, nvme_matched = sys.argv[1:8]

def get_first_line(cmd):
    proc = subprocess.run(
        cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, encoding="utf-8", errors="replace", check=False
    )
    for line in proc.stdout.splitlines():
        s = line.strip()
        if s:
            return s
    return ""

manifest = {
    "schema_version": "PARAMECIUM_EXPB_TOOL_VERSIONS_v1",
    "generated_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
    "os_system": platform.system(),
    "os_machine": platform.machine(),
    "scratch_dir": scratch_dir,
    "nvme_mounted": nvme_mounted == "true",
    "nvme_ec2_model_matched": nvme_matched == "true",
    "parties_repo_url": repo_url,
    "parties_install_dir": install_dir,
    "parties_commit_sha": commit_sha,
    "parties_help_verified": True,
    "tools": {
        "bowtie2": get_first_line(["bowtie2", "--version"]),
        "samtools": get_first_line(["samtools", "--version"]),
        "bedtools": get_first_line(["bedtools", "--version"]),
        "perl": get_first_line(["perl", "-e", "print $^V"]),
        "python3": get_first_line(["python3", "--version"]),
        "curl": get_first_line(["curl", "--version"]),
    },
}

out_path = Path(manifest_out)
out_path.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8")
print(json.dumps(manifest, indent=2, sort_keys=True))
PY
