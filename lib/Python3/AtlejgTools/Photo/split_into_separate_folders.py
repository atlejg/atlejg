from pathlib import Path
import shutil

# Configuration
source_folder = Path('.')
pics_per_folder = 999

# Supported image formats
extensions = {".jpg", ".jpeg", ".png", ".webp", ".gif", ".bmp", ".tif", ".tiff"}

# Get all pictures directly in the source folder
pictures = sorted(
    p for p in source_folder.iterdir()
    if p.is_file() and p.suffix.lower() in extensions
)

# Distribute pictures into numbered folders
for i, picture in enumerate(pictures):
    folder_number = i // pics_per_folder + 1
    destination_folder = source_folder / str(folder_number)

    destination_folder.mkdir(exist_ok=True)

    shutil.move(str(picture), str(destination_folder / picture.name))

print(f"Done! Moved {len(pictures)} pictures into "
      f"{(len(pictures) + pics_per_folder - 1) // pics_per_folder} folders.")
