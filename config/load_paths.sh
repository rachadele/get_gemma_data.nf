# Source this file to export the keys in config/paths.env that are not already set in the environment.
_pp_file="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/paths.env"
while IFS='=' read -r _pp_k _pp_v; do
  case "$_pp_k" in ''|\#*) continue ;; esac
  if [ -z "${!_pp_k:-}" ]; then export "$_pp_k=$_pp_v"; fi
done < "$_pp_file"
unset _pp_file _pp_k _pp_v
