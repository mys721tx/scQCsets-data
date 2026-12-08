#!/usr/bin/env bash
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Fetch the EBI files of a batch on a Linode in London for a build host.
#
# EBI is at Hinxton near Cambridge. Its downloads can be slow from a
# build host far away. A Nanode in gb-lon fetches them with wget instead.
# The build host then finds them in raw/. download.py keeps each file
# whose sha256 matches.
#
# The build host runs batch.py. RELAY_HOST names it for ssh. RELAY_DATA is
# the path of its clone of scQCsets-data below its home. It is
# WorkSpace/scQCsets-data by default.
#
# Run every step from your own machine, in this order:
#
#   provision/ebi-relay.sh create         Creates the firewall and the
#                                         Linode. Prints its IP.
#   provision/ebi-relay.sh ip             Prints the IP of the Linode.
#   provision/ebi-relay.sh setup          Installs wget and rsync on it.
#   provision/ebi-relay.sh urls [TODO [STATUS]]
#                                         Lists the EBI files of the bundles
#                                         of TODO on RELAY_HOST that STATUS
#                                         does not mark ok. TODO is
#                                         todo.txt by default. TODO all takes every
#                                         bundle of references/. STATUS is
#                                         raw/batch/bundles.tsv by default.
#                                         Give raw/batch/fixture.tsv for a
#                                         --fixture-only run.
#   provision/ebi-relay.sh fetch          Starts wget on the Linode.
#   provision/ebi-relay.sh status         Shows how far wget has got.
#   provision/ebi-relay.sh sync           Prints the command that pulls the
#                                         files into raw/ on RELAY_HOST.
#   provision/ebi-relay.sh delete         Deletes the Linode and the
#                                         firewall.
#
# RELAY_HOST needs the public half of the key once:
#   scp ~/.ssh/linode_id_ed25519.pub "$RELAY_HOST":.ssh/
#
# The sync command can run while wget still fetches. It pulls only what
# is new.
#
# create gives the Linode a random label such as gb-lon-3f9a1c2e. It keeps
# the label in raw/ebi-relay.label. The other steps find the Linode by it.
# delete removes the file. The Linode has no backups. It is disposable.
#
# The firewall is disposable too. It has the label of the Linode. It
# accepts SSH on port 22 and ICMP and drops all other inbound traffic.
# All outbound traffic passes.
#
# The root password is random and is not kept. Log in with the keys of
# the Linode users in RELAY_USERS. It is the user of the linode-cli
# profile by default. Reset the password in Cloud Manager when the
# console needs it.
#
# Every ssh to the Linode, from your machine and from RELAY_HOST, logs in
# with public key authentication and ~/.ssh/linode_id_ed25519 alone. Set
# RELAY_KEY to use another key.
#
# The Linode is a Nanode with 25 GB of disk. A larger batch needs a
# larger plan. Set RELAY_TYPE to one such as g6-standard-1 with 50 GB.

set -euo pipefail

# The label file sits in raw/. Git ignores raw/.
STATE=$(cd "$(dirname "$0")/.." && pwd)/raw/ebi-relay.label
DATA=${RELAY_DATA:-WorkSpace/scQCsets-data}
KEY=${RELAY_KEY:-$HOME/.ssh/linode_id_ed25519}
# Every ssh to the Linode, here and on RELAY_HOST, logs in with public key
# authentication and with KEY alone.
SSH=(ssh -o StrictHostKeyChecking=accept-new -o PubkeyAuthentication=yes -o IdentitiesOnly=yes -i "$KEY")

label() {
	if [[ ! -s $STATE ]]; then
		echo "No relay in $STATE. Run create first." >&2
		exit 1
	fi
	cat "$STATE"
}

# Each reads the label into a variable first. set -e does not stop on a
# failed $(label) inside an argument. An empty label matches every Linode.
ip() {
	local name
	name=$(label) || exit 1
	linode-cli linodes list --label "$name" --text --no-headers --format ipv4 |
		awk '{print $1}'
}

id() {
	local name found
	name=$(label) || exit 1
	found=$(linode-cli linodes list --label "$name" --text --no-headers --format id)
	if [[ ! $found =~ ^[0-9]+$ ]]; then
		echo "Expected one Linode labelled $name, found: ${found:-none}" >&2
		exit 1
	fi
	echo "$found"
}

# The ID of the firewall of the relay.
firewall() {
	local name found
	name=$(label) || exit 1
	found=$(linode-cli firewalls list --label "$name" --text --no-headers --format id)
	if [[ ! $found =~ ^[0-9]+$ ]]; then
		echo "Expected one firewall labelled $name, found: ${found:-none}" >&2
		exit 1
	fi
	echo "$found"
}

# The inbound rules of the firewall. Each takes any IPv4 or IPv6 source.
RULES='[
	{"label": "ssh", "action": "ACCEPT", "protocol": "TCP", "ports": "22",
	 "addresses": {"ipv4": ["0.0.0.0/0"], "ipv6": ["::/0"]}},
	{"label": "icmp", "action": "ACCEPT", "protocol": "ICMP",
	 "addresses": {"ipv4": ["0.0.0.0/0"], "ipv6": ["::/0"]}}
]'

# relay [SSH OPTIONS] -- COMMAND runs COMMAND as root on the Linode.
relay() {
	local address options=()
	while [[ $1 != -- ]]; do
		options+=("$1")
		shift
	done
	shift
	address=$(ip) || exit 1
	if [[ -z $address ]]; then
		echo "The relay has no IP. Check it with linode-cli." >&2
		exit 1
	fi
	"${SSH[@]}" ${options[@]+"${options[@]}"} "root@$address" "$@"
}

create() {
	if [[ -s $STATE ]]; then
		echo "A relay already exists: $(cat "$STATE"). Delete it first." >&2
		exit 1
	fi
	local name users wall
	users=${RELAY_USERS:-$(linode-cli profile view --text --no-headers --format username)}
	name=gb-lon-$(openssl rand -hex 4)
	mkdir -p "$(dirname "$STATE")"
	echo "$name" >"$STATE"
	wall=$(linode-cli firewalls create \
		--label "$name" \
		--rules.inbound "$RULES" \
		--rules.inbound_policy DROP \
		--rules.outbound_policy ACCEPT \
		--text --no-headers --format id) || {
		rm "$STATE"
		exit 1
	}
	linode-cli linodes create \
		--backups_enabled false \
		--image linode/arch \
		--interface_generation linode \
		--interfaces "[{\"firewall_id\":$wall,\"public\":{}}]" \
		--maintenance_policy linode/migrate \
		--region gb-lon \
		--type "${RELAY_TYPE:-g6-nanode-1}" \
		--label "$name" \
		--authorized_users "$users" \
		--root_pass "$(openssl rand -base64 32)" \
		--disk_encryption enabled \
		--text --no-headers --format id >/dev/null || {
		linode-cli firewalls delete "$wall"
		rm "$STATE"
		exit 1
	}
	local number
	number=$(id) || exit 1
	until [[ $(linode-cli linodes view "$number" --text --no-headers --format status) == running ]]; do
		sleep 10
	done
	ip
}

setup() {
	relay -T -- pacman -Sy --noconfirm --needed wget rsync
}

# The URLs of the files on EBI of the bundles of TODO that STATUS does not
# mark ok. Each lands in raw/ under its own name.
urls() {
	local todo=${1:-todo.txt} status=${2:-raw/batch/bundles.tsv}
	ssh "${RELAY_HOST:?Set RELAY_HOST to the build host.}" bash -s -- "$DATA" "$todo" "$status" <<'EOF' | relay -T -- 'cat > ebi-urls.txt && wc -l ebi-urls.txt'
set -euo pipefail
cd "$1"
mkdir -p raw/batch
touch "$3"
if [[ $2 == all ]]; then
	find references -mindepth 2 -name '*.yaml' | sed 's#^references/##; s#\.yaml$##'
else
	cat "$2"
fi |
	grep -vxFf <(awk -F'\t' '$3 == "ok" {print $1}' "$3") |
	while read -r bundle; do
		grep -hoE 'https://ftp\.(ebi\.ac\.uk|ensembl\.org)/[^ ]+' "references/$bundle.yaml" || true
	done |
	sort -u
EOF
}

# wget runs as a transient systemd unit. It goes on when ssh drops. The
# unit is gone once wget ends well. Its output stays in the journal.
fetch() {
	# A failed run leaves its unit behind. Clear it so the name is free.
	relay -T -- systemctl reset-failed ebi-fetch 2>/dev/null || true
	relay -T -- systemd-run --unit=ebi-fetch --working-directory=/root \
		wget -c -nv --tries=10 --waitretry=300 --retry-connrefused -P raw -i ebi-urls.txt
}

status() {
	relay -T -- 'systemctl is-active ebi-fetch; journalctl --no-pager -n 5 -u ebi-fetch; ls raw | wc -l; du -sh raw'
}

# The Linode may not reach RELAY_HOST. RELAY_HOST pulls from the Linode
# instead. This prints the command to run there. Its ssh takes KEY from the
# forwarded agent. The public half of KEY on RELAY_HOST picks it out of
# the others.
sync() {
	local address
	address=$(ip) || exit 1
	echo "cd ~/$DATA && rsync -av --partial -e 'ssh -o StrictHostKeyChecking=accept-new -o PubkeyAuthentication=yes -o IdentitiesOnly=yes -i ~/.ssh/$(basename "$KEY").pub' root@$address:raw/ raw/"
}

delete() {
	local number wall
	number=$(id) || exit 1
	wall=$(firewall) || exit 1
	linode-cli linodes delete "$number"
	linode-cli firewalls delete "$wall"
	rm "$STATE"
}

case ${1:-} in
create | ip | setup | fetch | status | sync | delete) "$1" ;;
urls) urls "${2:-}" "${3:-}" ;;
*)
	sed -n '3,/^set /p' "$0" | grep '^#' | sed 's/^# \{0,1\}//' >&2
	exit 2
	;;
esac
